'use strict';
const speciesPicker=(()=>{
  const groups={
    'Human & animals':{hsa:'Human',mmu:'Mouse',rno:'Rat',ssc:'Pig',bta:'Cattle',oas:'Sheep',chx:'Goat',ecb:'Horse',gga:'Chicken',apla:'Duck',mgp:'Turkey',cfa:'Dog',fca:'Cat',ocu:'Rabbit',dre:'Zebrafish',sasa:'Atlantic salmon',mcc:'Rhesus macaque',ptr:'Chimpanzee',xla:'African clawed frog',dme:'Fruit fly',aga:'Mosquito',cel:'Nematode'},
    'Plants':{ath:'Arabidopsis',osa:'Rice (japonica)',zma:'Maize',taes:'Bread wheat',gmx:'Soybean',hvg:'Barley',sbi:'Sorghum',ghi:'Upland cotton',bna:'Rapeseed',ahf:'Peanut',han:'Sunflower',sly:'Tomato',sot:'Potato',csv:'Cucumber',vvi:'Grape',brp:'Field mustard',mesc:'Cassava',pop:'Black cottonwood'},
    'Microorganisms':{sce:'Budding yeast',eco:'E. coli K-12',ecs:'E. coli Sakai'}
  };
  const favorites=Object.assign({},...Object.values(groups));
  const all=organisms;
  const entries=new Map();
  const hasGO=code=>Object.hasOwn(all,code);
  const hasKEGG=code=>!all[code]?.goOnly;
  function support(code){
    const x=all[code];
    if(x.gp)return x.kegg===false?'Online GO':x.kegg===true?'Online GO + KEGG':'Online · '+x.gp;
    return x.builtin?'Built-in GO':x.hub?'Local OrgDb':'Custom only';
  }
  function add(code,latin,alias=''){
    const name=favorites[code]||all[code]?.name||alias||latin;
    const query=[code,name,alias,latin,all[code]?.gp,all[code]?.hub,all[code]?.taxon].join(' ').toLowerCase();
    entries.set(code,{code,name,latin,query});
  }
  for(const code of Object.keys(favorites))if(hasGO(code))add(code,all[code].latin);
  for(const [code,x] of Object.entries(all))add(code,x.latin);
  function field(id,value){
    const option=(code,label)=>'<option value="'+esc(code)+'" '+(value===code?'selected':'')+'>'+esc(label)+'</option>';
    const common=Object.entries(groups).map(([title,choices])=>'<optgroup label="'+title+'">'+
      Object.entries(choices).filter(([k])=>hasGO(k)).map(([k,v])=>option(k,v)).join('')+'</optgroup>').join('');
    const other=Object.hasOwn(favorites,value)?'':option(value,entries.get(value)?.name||value);
    return '<div class="oraOrganism"><label>Organism<span class="select"><select id="'+id+'">'+other+common+
      '<option value="search">Search all species...</option></select>'+ic('chevron-down')+'</span></label>'+
      '<button type="button" class="icon" data-ora="species" aria-label="Search all species" title="Search all species">'+ic('search')+'</button></div>';
  }
  function open(select){
    dialog.innerHTML='<div class="panelhead"><h2>Find an organism</h2>'+icon('close','x','Close')+'</div>'+
      '<div class="oraFinder"><input type="search" aria-label="Search species" placeholder="Common name, scientific name or code" autofocus>'+
      '<div class="oraStatus" role="status"></div><div class="oraMatches"></div></div>';
    const input=dialog.querySelector('input'),status=dialog.querySelector('.oraStatus'),list=dialog.querySelector('.oraMatches');
    let note='Organisms and genome builds',limit=50;
    function draw(){
      if(!input.isConnected)return;
      const term=input.value.trim().toLowerCase();
      const hits=Array.from(entries.values()).filter(x=>x.query.includes(term));
      if(term)hits.sort((a,b)=>Number(b.code===term)-Number(a.code===term)||Number(b.name.toLowerCase().startsWith(term))-Number(a.name.toLowerCase().startsWith(term)));
      status.textContent=hits.length.toLocaleString()+(hits.length===1?' match':' matches')+(note?' · '+note:'');
      list.innerHTML=hits.slice(0,limit).map(({code,name,latin})=>'<button type="button" data-species="'+esc(code)+'"><span><b>'+
        esc(name)+'</b>'+(latin===name?'':'<em>'+esc(latin)+'</em>')+'</span><span>'+esc(code)+'</span><strong>'+esc(support(code))+'</strong></button>').join('')+
        (hits.length>limit?'<button type="button" class="oraNext">Show more</button>':'');
    }
    list.onclick=e=>{
      const item=e.target.closest('button');
      if(!item)return;
      if(item.classList.contains('oraNext')){limit+=50;draw();return}
      const key=item.dataset.species;
      if(!Array.from(select.options).some(o=>o.value===key))select.add(new Option(entries.get(key).name,key));
      select.value=key;
      dialog.close();
      select.dispatchEvent(new Event('change',{bubbles:true}));
    };
    input.oninput=()=>{limit=50;draw();list.scrollTop=0};
    dialog.showModal();lucide.createIcons();draw();
  }
  return {field,open,hasGO,hasKEGG};
})();
