'use strict';

// Keep every geometry and label inside the SVG so exports do not need the web stylesheet.
const figures = (() => {
  const navy='#115e95', blue='#2584b8', pale='#cbd6df', ink='#17283b', gray='#74879a', teal='#007d78',orange='#ca5721';
  const notSelected=()=>'Not selected';
  const chrName=()=>'Chromosome';
  const txt=(x,y,text,size=12,weight=400,anchor='middle',color=ink,extra='')=>
    `<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${color}" text-anchor="${anchor}" ${extra}>${esc(text)}</text>`;
  const rect=(x,y,w,h,color)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${color}"/>`;
  const line=(x,y,a,b,color='#e3eaf0',stroke=1,dash='')=>
    `<line x1="${x}" y1="${y}" x2="${a}" y2="${b}" stroke="${color}" stroke-width="${stroke}" stroke-dasharray="${dash||'none'}"/>`;
  const tip=(msg,body)=>`<g data-hint="${esc(msg)}">${body}</g>`;
  function groupBy(rows,key){
    const groups=new Map();
    for(const g of rows){
      const id=String(g[key]);
      if(!groups.has(id))groups.set(id,[]);
      groups.get(id).push(g);
    }
    return [...groups].sort(([a],[b])=>a.localeCompare(b,'en',{numeric:true}));
  }
  function summary(rows,w,h){
    const total=rows.length, n=rows.filter(g=>g.eGene).length;
    const x=w/2,y=98,r=73, length=2*Math.PI*r;
    const ring=(color,part)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="none" stroke="${color}" stroke-width="27" transform="rotate(-90 ${x} ${y})" stroke-dasharray="${length*part} ${length}"/>`;
    let s=tip(notSelected()+': '+(total-n),ring(pale,1))+tip('eGene: '+n,ring(navy,n/total))+
      txt(x,y+3,(100*n/total).toFixed(1)+'%',28,700)+txt(x,y+23,'eGenes',13,550,'middle',gray);
    const left=Math.max(12,x-123);
    for(const [i,count] of [n,total-n].entries()){
      const a=h-47+29*i;
      s+=rect(left,a-10,11,11,i?pale:navy)+txt(left+19,a,i?notSelected():'eGene',13,550,'start')+
        txt(w-left,a,count+'  ('+(100*count/total).toFixed(1)+'%)',13,600,'end');
    }
    return s;
  }
  function axes(w,h,maxValue,yLabel,xLabel,counts=false){
    const raw=maxValue/5, unit=10**Math.floor(Math.log10(raw));
    let step=[1,1.5,2,2.5,3,4,5,6,8,10].map(v=>v*unit).find(v=>v>=raw)||10*unit;
    if(counts)step=Math.max(1,Math.ceil(step));
    const ticks=Math.ceil(maxValue/step),top=counts?24:26,bottom=h-51,x0=w<540?48:55,x1=w-(w<540?5:16);
    const y=v=>bottom-(bottom-top)*v/(ticks*step);
    let grid='',axes=line(x0,top-3,x0,bottom,ink,1.4)+line(x0,bottom,x1,bottom,ink,1.4);
    for(let i=0;i<=ticks;i++){
      const v=i*step,yy=y(v);
      if(i)grid+=line(x0,yy,x1,yy);
      axes+=txt(x0-9,yy+4,+v.toPrecision(4),12,400,'end')+line(x0-4,yy,x0,yy,ink);
    }
    const vertical=txt(0,0,yLabel,14,600,'middle',ink,`transform="translate(13 ${(bottom+top)/2}) rotate(-90)"`);
    axes+=txt((x0+x1)/2,h-8,xLabel,w<480?12:14,650)+vertical.replace('(P lead)','(<tspan font-style="italic">P</tspan><tspan baseline-shift="sub" font-size="10">lead</tspan>)');
    return {x0,x1,top,bottom,y,grid,axes};
  }
  function bars(rows,w,h){
    const chr=Boolean(rows[0].chromosome);
    const groups=groupBy(rows,chr?'chromosome':'n_cis');
    const xlabel=chr?chrName():'cis-SNPs per gene';
    const {x0,x1,bottom,y,grid,axes:base}=axes(w,h,Math.max(...groups.map(g=>g[1].length)),'Number of genes',xlabel,true);
    const dx=(x1-x0)/groups.length,bw=Math.min(62,.74*dx);
    let s=grid;
    groups.forEach(([key,genes],i)=>{
      const n=genes.length,m=genes.filter(g=>g.eGene).length,x=x0+dx*(i+.5);
      const desc=xlabel+' '+key+' · eGene: '+m+' · '+notSelected()+': '+(n-m);
      s+=tip(desc,rect(x-bw/2,y(n-m),bw,bottom-y(n-m),pale)+rect(x-bw/2,y(n),bw,y(n-m)-y(n),navy)+
        txt(x,y(n)-6,n,dx<20?9:11,700)+txt(x,bottom+17,key,dx<20?9:12))+line(x,bottom,x,bottom+4,ink);
    });
    return s+base;
  }
  function scatter(rows,w,h,q){
    const byChr=Boolean(rows[0].chromosome),physical=Boolean(rows[0].lead_position);
    const groups=byChr?groupBy(rows,'chromosome'):[['',rows]];
    const score=q ? g=>g.gene_q : g=>-Math.log10(Math.max(Number.MIN_VALUE,g.lead_p));
    const cut=result.params.alpha;
    const max=q ? 1 : rows.reduce((a,g)=>Math.max(a,score(g)),.1)*1.08;
    const xlabel=byChr?physical?chrName():'Chromosome (gene order within blocks)':'Gene index';
    const {top,bottom,x0,x1,y,grid,axes:base}=axes(w,h,max,q?'Gene-level q value':'−log₁₀(P lead)',xlabel);
    const dx=(x1-x0)/groups.length;
    let s=grid,points='',labels='';
    const coords=[];
    groups.forEach(([chr,genes],i)=>{
      const start=x0+dx*i;
      if(byChr){
        if(i)s+=line(start,top,start,bottom,'#e7edf1');
        s+=txt(start+dx/2,bottom+17,chr,dx<20?9:12)+line(start+dx/2,bottom,start+dx/2,bottom+4,ink);
      }
      const positions=genes.map(g=>g.lead_position);
      const lo=positions.reduce((a,b)=>Math.min(a,b),Infinity),hi=positions.reduce((a,b)=>Math.max(a,b),-Infinity);
      genes.forEach((g,j)=>{
        const frac=physical?(hi===lo ? .5 : .10+.80*(g.lead_position-lo)/(hi-lo)):(j+.5)/genes.length;
        const x=start+frac*dx,yy=y(score(g));
        const color=q?(g.eGene?teal:gray):(i%2?blue:navy);
        if(!byChr&&j%Math.ceil(rows.length/Math.max(2,Math.floor(w/68)))===0)s+=txt(x,bottom+17,j+1);
        const place=byChr?' · chr'+chr+(physical?':'+g.lead_position:''):'';
        const msg=g.gene_id+' · '+g.lead_snp+place+' · P = '+g.lead_p.toPrecision(3)+' · q = '+g.gene_q.toPrecision(3);
        points+=tip(msg,`<circle cx="${x}" cy="${yy}" r="${w<540?1.7:rows.length>260?2.1:2.8}" fill="${color}" stroke="white" stroke-width=".4"/>`);
        coords.push({x,yy,g});
      });
    });
    if(q){
      const yy=y(cut);
      s+=line(x0,yy,x1,yy,orange,1.4,'5 4');
      labels+=txt(x1-5,yy-6,'q = '+cut,12,650,'end',orange,'stroke="white" stroke-width="3" paint-order="stroke"');
    }else{
      const used=[];
      for(const {x,yy,g} of coords.sort((a,b)=>a.yy-b.yy)){
        const label=g.gene_id, len=label.length*7.6;
        if(len>x1-x0-12)continue;
        const cx=Math.min(x1-len/2-3,Math.max(x0+len/2+2,x));
        if(used.some(v=>Math.abs(v.x-cx)<(v.len+len)/2+18))continue;
        used.push({x:cx,len});
        labels+=line(x,yy-4,cx,yy-11,gray)+txt(cx,yy-14,label,12,650,'middle',ink,'stroke="white" stroke-width="3" paint-order="stroke"');
        if(used.length>=5)break;
      }
    }
    return s+points+base+'<g pointer-events="none">'+labels+'</g>';
  }
  function panels(){
    const hasChr=Boolean(result.genes[0].chromosome);
    const names=[
      ['calls','eGene discovery','chart-pie'],
      ['counts',hasChr?'Genes by chromosome':'Genes by cis-SNP count','chart-column-stacked'],
      ['lead','Lead SNP associations','chart-scatter'],
      ['q','Gene-level q values','chart-no-axes-combined']
    ];
    return '<div class="figures">'+names.map(([id,title,symbol])=>
      `<section class="panel chart ${id}"><div class="panelhead"><h2>${ic(symbol)}${title}</h2>
       <div class="actions">${icon('svg:'+id,'download','Download SVG')}${icon('zoom:'+id,'maximize-2','Expand')}</div></div>
       <div class="graphic" data-chart="${id}" aria-label="${title}"></div></section>`).join('')+'</div>';
  }
  function renderChart(el,exporting=false){
    const id=el.dataset.chart,rows=result.genes;
    const groups=groupBy(rows,rows[0].chromosome?'chromosome':'n_cis');
    const compact=el.clientWidth<680&&!exporting;
    const longest=Math.max(...groups.map(([key])=>key.length));
    const width=compact?54+groups.length*Math.max(12,longest*5.5+1):80+groups.length*Math.max(25,longest*8+8);
    const legend=id==='counts'||id==='q';
    const w=Math.max(exporting?(id==='calls'?350:1060):el.clientWidth,id==='calls'?246:rows[0].chromosome||id==='counts'?width:270);
    const big=!exporting&&el.closest('dialog');
    const h=id==='calls'?252:(big?410:id==='counts'?222:260);
    const height=h+(legend?30:0);
    let shape=id==='calls'?summary(rows,w,h):id==='counts'?bars(rows,w,h):scatter(rows,w,h,id==='q');
    if(legend){
      const a=w/2-89,b=a+82;
      shape+=rect(a,h+7,11,11,id==='q'?teal:navy)+txt(a+17,h+17,'eGene',12,550,'start')+
        rect(b,h+7,11,11,id==='q'?gray:pale)+txt(b+17,h+17,notSelected(),12,550,'start');
    }
    const title=el.getAttribute('aria-label');
    const svg=`<svg xmlns="http://www.w3.org/2000/svg" role="img" width="${w}" height="${height}" viewBox="0 0 ${w} ${height}" font-family="Arial, Microsoft YaHei, sans-serif"><title>${esc(title)}</title>${rect(0,0,w,height,'white')}${shape}</svg>`;
    if(exporting)return svg;
    el.innerHTML=svg;
    el.onpointermove=e=>{
      const hint=e.target.closest('[data-hint]')?.dataset.hint;
      const box=$('#tooltip');
      box.hidden=!hint;
      if(!hint)return;
      box.textContent=hint;
      box.style.left=Math.max(5,Math.min(e.clientX+10,innerWidth-box.offsetWidth-8))+'px';
      box.style.top=Math.max(5,e.clientY-box.offsetHeight-12)+'px';
    };
    el.onpointerleave=()=>$('#tooltip').hidden=true;
  }
  function zoom(id){
    const el=main.querySelector('[data-chart="'+id+'"]');
    dialog.innerHTML=`<div class="panelhead"><h2>${esc(el.getAttribute('aria-label'))}</h2><div class="actions">${icon('svg:'+id,'download','Download SVG')}${icon('close','x','Close')}</div></div>`;
    dialog.append(el.cloneNode(false));
    dialog.append($('#tooltip'));
    dialog.showModal();
    renderChart(dialog.querySelector('.graphic'));
    lucide.createIcons();
  }
  function download(id){
    const el=main.querySelector('[data-chart="'+id+'"]');
    save('LMM-eGene_'+result.params.model+'_'+id+'.svg',renderChart(el,true),'image/svg+xml');
  }
  return {panels,zoom,download,draw:()=>document.querySelectorAll('.graphic').forEach(el=>renderChart(el))};
})();
