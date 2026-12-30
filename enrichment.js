'use strict';
const enrichment=(()=>{
  let setupDb;
  const modes={online:'GO + KEGG (automatic)',go:'GO (built-in)',gmt:'GO + KEGG (local GMT)',kegg:'KEGG only (local GMT)',custom:'Custom GO + KEGG'};
  const standalone=m=>m==='custom'||m==='kegg';
  let organism='hsa',method='online',customFile;
  function choicesFor(org){
    const ref=organisms[org],choices={...modes};
    if(!ref?.gp)delete choices.online;
    else if(ref.kegg===false)choices.online='GO online (no KEGG)';
    if(!ref?.builtin){
      if(ref?.hub)choices.go='GO (local OrgDb)';
      else {delete choices.go;delete choices.gmt}
    }
    return choices;
  }
  function suitable(org,mode){
    const choices=choicesFor(org==='custom'?'hsa':org);
    return Object.hasOwn(choices,mode)?mode:Object.keys(choices)[0];
  }
  function agree(species,setup=false){
    const modal=document.getElementById('consent');
    if(modal.open)return Promise.resolve(false);
    document.getElementById('consent-species').textContent=organisms[species].latin;
    const decline=document.getElementById('consent-no');
    decline.textContent=setup?(organisms[species].builtin?'Use local GO':'Keep local'):'Cancel';
    decline.onclick=document.getElementById('consent-close').onclick=()=>modal.close('local');
    document.getElementById('consent-yes').onclick=()=>modal.close('send');
    // Escape must not reuse a previous approval.
    modal.returnValue='local';
    return new Promise(resolve=>{
      modal.addEventListener('close',()=>resolve(modal.returnValue==='send'),{once:true});
      modal.showModal();
    });
  }
  function controls(setup,fixed,org,mode){
    const taxon=fixed||standalone(mode)?'':speciesPicker.field(setup?'oraTaxon':'oraSpecies',org);
    const ref=organisms[org],dbId=setup?'setupDb':'resultDb';
    const local=(mode==='go'||mode==='gmt')&&ref&&!ref.builtin;
    const db=!local?'':ref.hub?
      '<a href="https://annotationhub.bioconductor.org/fetch/'+ref.fetchId+'" rel="noreferrer" target="_blank">Download '+ref.hub+'</a>'+
      '<input type="file" id="'+dbId+'" hidden accept=".sqlite,.db">'+button(dbId,'database','Open OrgDb')+
      '<span id="'+dbId+'Name">'+esc((setup?setupDb:state?.db)?.name||'')+'</span>':
      '<span>No GO records. Select custom annotations.</span>';
    const choices=choicesFor(org==='custom'?'hsa':org);
    const notice=mode==='online'?'<span class="onlineNote">'+
      (ref.kegg===false?'KEGG unavailable for this build. ':'')+
      'With your permission, g:Profiler receives selected and tested gene IDs only. <a target="_blank" rel="noreferrer" href="https://biit.cs.ut.ee/gprofiler/page/apis">API</a></span>':
      !standalone(mode)&&!ref?.gp?'<span class="onlineNote">No online match for this organism. Local annotations only.</span>':'';
    const id=setup?'setupAnnotation':'resultAnnotation';
    const isGMT=mode==='gmt'||mode==='kegg';
    const file=mode==='go'||mode==='online'?'':'<input hidden id="'+id+'" type="file" accept="'+(isGMT?'.gmt,.txt,.tsv':'.csv,.tsv,.txt')+'">'+
      button(id,'folder-open',isGMT?'Choose KEGG GMT':'Annotation file')+(isGMT?'':button('template','download','Template'))+
      '<span id="'+id+'Name">'+(setup&&customFile?esc(customFile.name):'')+'</span>';
    return taxon+select(setup?'oraMethod':'oraMode','Annotations',choices,mode)+db+file+notice;
  }
  async function annotation(file){
    if(!file||!file.size)throw Error('Choose a nonempty annotation file.');
    return file.text();
  }
  function options(demo){
    const org=demo?'hsa':organism;
    return {species:standalone(method)?'custom':org,mode:suitable(org,method)};
  }
  async function prepare(demo){
    const config=options(demo);
    if(config.mode==='online'){
      if(await agree(config.species,true))config.consent=true;
      else if(organisms[config.species].builtin)config.mode='go';
      else config.declined=true;
      return config;
    }
    if(method!=='go'&&customFile)config.gmt=await annotation(customFile);
    if(!demo&&!standalone(method)&&setupDb)config.db=setupDb;
    return config;
  }
  function settings(demo,running,model){
    return '<fieldset class="panel oraSetup" '+(running?'disabled':'')+'><h2>'+ic('network')+'Functional enrichment</h2>'+
      (demo?'<span class="oraExample">'+cohorts[model]+' · Human</span>':'')+
      controls(true,demo,demo?'hsa':organism,options(demo).mode)+'</fieldset>';
  }
  let state;
  const narrow=matchMedia('(max-width: 820px)');
  narrow.addEventListener('change',()=>{if(state?.report)update()});
  function panel(run){
    if(state?.run!==run){
      const report=run.enrichment;
      const count=run.genes.filter(g=>g.eGene).length;
      const chosen=report||run.annotation||{};
      state={run,report,species:chosen.species||'hsa',keyType:chosen.keyType||'AUTO',
        db:run.annotation?.db,mode:chosen.mode||'go',error:report?'':run.enrichmentError||''};
      if(!report&&run.annotation&&count&&count<run.genes.length&&!run.annotation.declined){
        const consent=run.annotation.consent;
        delete run.annotation.consent;
        queueMicrotask(()=>start(run,consent));
      }
    }
    return '<section class="panel chart" id="ora">'+content()+'</section>';
  }
  function select(id,label,choices,current){
    return '<label>'+label+'<span class="select"><select id="'+id+'">'+
      Object.entries(choices).map(([key,v])=>'<option value="'+key+'" '+(key===current?'selected':'')+'>'+v+'</option>').join('')+
      '</select>'+ic('chevron-down')+'</span></label>';
  }
  function button(action,symbol,label,cls=''){
    return '<button class="btn '+cls+'" data-ora="'+action+'">'+ic(symbol)+label+'</button>';
  }
  function content(){
    const {run,report:r,mode,species,error,busy}=state;
    const count=run.genes.filter(g=>g.eGene).length,valid=count>0&&count<run.genes.length;
    const chart=r?enrichmentChart.svg(r,narrow.matches):'';
    const tools=r?'<div class="flex">'+(r.unmatched.length?button('unmapped','file-question-mark','Unmatched IDs'):'')+
      (r.rows.length?button('csv','table-2','All terms'):'')+(chart?button('svg','download','SVG'):'')+'</div>':'';
    const head='<div class="panelhead"><h2>'+ic('network')+(mode==='go'||(mode==='online'&&organisms[species]?.kegg===false)?'GO enrichment':mode==='kegg'?'KEGG enrichment':'GO &amp; KEGG enrichment')+'</h2>'+tools+'</div>';
    if(!valid)return head+'<p>Enrichment requires both selected and unselected genes.</p>';
    const fixed=run.demo||run.study;
    const inputs=controls(false,fixed,species,mode);
    const actions='<fieldset '+(busy?'disabled':'')+'>'+inputs+
      (busy?'<span role="status">Testing gene sets…</span>':button('run','refresh-cw',r?'Recalculate':'Run enrichment','primary'))+
      '<span class="oraCount">'+count.toLocaleString()+' eGenes / '+run.genes.length.toLocaleString()+' tested genes</span></fieldset>';
    const info='<details class="oraInfo"><summary>Methods and annotations</summary><p>Foreground: final eGenes (q ≤ '+run.params.alpha+'). Input universe: all tested genes. '+
      (mode==='online'?'g:Profiler uses a custom background of tested IDs and reports effective counts after mapping. The one-sided hypergeometric P value is calculated locally from those counts. The gProfiler_FDR column is the service-adjusted value, not the nominal P value. Tables exclude root terms and retain overlapping terms with 5–500 background genes. Up to five per category with P &lt; 0.05 and at least three hits are plotted. Area represents hits; color represents −log₁₀(P).':
      'Unmatched IDs remain in the universe. Mapped duplicates count once. One-sided hypergeometric tests with BH correction across all eligible sets (5–500 background genes).</p><p>Up to five terms per category with nominal P &lt; 0.05 and at least 3 hits. Area represents hits; color represents −log₁₀(P). KEGG requires your own permitted pathway file. KEGG-only GMT must use exact gene IDs.')+'</p></details>';
    const totals=r?.mode==='online'?r.N.toLocaleString()+' effective background · '+r.n.toLocaleString()+' effective foreground':r?.mapped!=null?r.mapped.toLocaleString()+' mapped genes · '+r.selectedMapped.toLocaleString()+' mapped eGenes':r?r.N.toLocaleString()+' background · '+r.n.toLocaleString()+' foreground':'';
    const out=r?'<div class="oraMeta">'+(run.demo?esc(run.cohort)+' · ':'')+esc(r.source)+' · '+totals+' · '+
      r.unmatched.length.toLocaleString()+(mode==='online'?' failed query IDs · ':' unmatched · ')+r.rows.length.toLocaleString()+' terms reported</div>'+
      (chart?'<div class="oraGraphic">'+chart+'</div>':'<p>No terms met the display criteria (P &lt; 0.05 and ≥3 hits).</p>'):'';
    return head+actions+(error||r?.warning?'<p role="alert">'+esc(error||r.warning)+'</p>':'')+out+info;
  }
  function update(){
    const root=document.getElementById('ora');
    if(!root)return;
    root.innerHTML=content();
    lucide.createIcons();
  }
  async function start(run,approved=false){
    const s=state;
    if(s.run!==run||s.busy)return;
    if(s.mode==='online'&&!approved&&!(await agree(s.species)))return;
    if(state!==s||s.run!==run)return;
    const custom=document.getElementById('resultAnnotation')?.files[0];
    s.busy=true;s.error='';s.report=null;update();
    try{
      const job={db:s.db,species:s.species,mode:s.mode,simulation:!!run.demo};
      if(s.mode==='online')job.consent=true;
      else if(s.mode!=='go'){
        const saved=run.annotation;
        job.gmt=!custom&&saved.mode===s.mode&&saved.species===s.species&&saved.gmt?saved.gmt:await annotation(custom);
      }
      job.genes=run.genes.map(({gene_id,eGene})=>({gene_id,eGene}));
      s.report=await localJob('enrichment',job);
      run.annotation={db:s.db,species:s.species,mode:s.mode,gmt:job.gmt};
      run.enrichment=s.report;
    }catch(err){
      s.error=err.message;
      if(s.mode==='online'&&organisms[s.species].builtin){
        try{
          const genes=run.genes.map(({gene_id,eGene})=>({gene_id,eGene}));
          s.report=await localJob('enrichment',{species:s.species,mode:'go',genes,simulation:!!run.demo});
          s.mode='go';run.enrichment=s.report;
          s.error+=' Showing local GO only. KEGG was not evaluated.';
        }catch{}
      }
    }
    finally{s.busy=false;if(state===s)update()}
  }
  document.addEventListener('change',e=>{
    if(['setupAnnotation','resultAnnotation'].includes(e.target.id)){
      const file=e.target.files[0];
      if(e.target.id==='setupAnnotation')customFile=file;
      document.getElementById(e.target.id+'Name').textContent=file?.name||'';
    }
    const {id,value}=e.target;
    if(id==='setupDb'||id==='resultDb'){
      const file=e.target.files[0];
      if(id==='setupDb')setupDb=file;else state.db=file;
      document.getElementById(id+'Name').textContent=file?.name||'';
      return;
    }
    if((id==='oraTaxon'||id==='oraSpecies')&&value==='search'){
      e.target.value=id==='oraTaxon'?organism:state.species;
      return speciesPicker.open(e.target);
    }
    if(id==='oraMethod'||id==='oraTaxon'){
      if(id==='oraMethod'){method=value;if(!organisms[organism]?.gp&&method==='online')organism='hsa'}else {organism=value;setupDb=null;method=suitable(organism,method);}
      customFile=null;render();
    }else if(id==='oraMode'||id==='oraSpecies'){
      if(id==='oraMode')state.mode=value;else {state.species=value;state.db=null;state.mode=suitable(value,state.mode);}
      if(standalone(state.mode)){state.species='custom';state.db=null;}
      else if(state.species==='custom')state.species='hsa';
      state.report=null;state.error='';state.run.enrichment=null;update();
    }
  });
  document.addEventListener('click',e=>{
    const action=e.target.closest('[data-ora]')?.dataset.ora;
    if(!action)return;
    if(action==='species')return speciesPicker.open(e.target.closest('.oraOrganism').querySelector('select'));
    if(action==='setupDb'||action==='resultDb')return document.getElementById(action).click();
    if(action==='setupAnnotation'||action==='resultAnnotation')return document.getElementById(action).click();
    if(action==='template')return save('annotation-template.csv','gene_id,category,term_id,term_name\nGene001,GO_BP,GO:0006412,Translation\nGene001,GO_MF,GO:0003723,RNA binding\nGene002,GO_CC,GO:0005737,Cytoplasm\nGene002,KEGG,map00010,Glycolysis / Gluconeogenesis\n');
    const {run,report:r}=state;
    const name='enrichment-'+(run.cohort||state.species)+'-'+(r?.mode||state.mode);
    if(action==='run')return start(run);
    if(action==='svg')save(name+'.svg',enrichmentChart.svg(r),'image/svg+xml');
    if(action==='csv')csv(name+'.csv',r.rows.map(row=>({...row,source:r.source,simulation:r.simulation})));
    if(action==='unmapped')csv(name+'-unmatched.csv',r.unmatched.map(gene_id=>({gene_id})));
  });
  return {panel,settings,options,prepare,reset(){setupDb=null;customFile=null;organism='hsa';method='online'}};
})();
