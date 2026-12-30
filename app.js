'use strict';
const $=s=>document.querySelector(s);
const main=$('#main'), dialog=$('#dialog');
const esc=x=>String(x).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const ic=(name,cls='')=>`<i data-lucide="${name}" class="${cls}"></i>`;
const icon=(action,name,title)=>`<button class="icon" data-act="${action}" title="${title}" aria-label="${title}">${ic(name)}</button>`;
const btn=(action,name,title,cls='')=>`<button class="btn ${cls}" data-act="${action}" title="${title}" aria-label="${title}">${ic(name)}<span>${title}</span></button>`;
const route=()=>['results','docs'].includes(location.hash.slice(1))?location.hash.slice(1):'analysis';
const models=()=>({subject_ri:['Subject random intercept','users-round','subjects'],kinship:['Kinship','network','kinship'],lowrank:['Low rank','layers','factors']});
const initial={model:'subject_ri',alpha:0.05};
const cohorts={subject_ri:'Simulated cells',kinship:'Simulated families',lowrank:'Simulated factors'};
let examples=null;
let pageNo=0,view='associations';
let params={...initial}, demo=true, files={}, names={}, preview='expression', result=null, running=false, status={}, error='',filter='',only=false,sort='gene_q',reverse=false;
const fields=()=>({
  expression:['Expression matrix','table-2','expression'],
  genotypes:['Genotype matrix','dna','genotypes'],
  cis:['cis-SNP map','git-fork','cis_map'],
  structure:[({subject_ri:'Subject mapping',kinship:'Kinship matrix',lowrank:'Factor matrix'})[params.model],models()[params.model][1],models()[params.model][2]],
  covariates:['Covariates','sliders-horizontal','covariates']
});
const fileName=k=>names[k]||fields()[k][2]+'.csv';
const size=bytes=>bytes<1048576?Math.ceil(bytes/1024)+' KiB':(bytes/1048576).toFixed(1)+' MiB';
const dim=(k,f)=>f.file?(k==='cis'?size(f.file.size)+' map':f.width.toLocaleString()+(f.width===1?' column · ':' columns · ')+size(f.file.size)):k==='cis'?f.length-1+' pairs':k==='structure'&&params.model==='subject_ri'?new Set(f.slice(1).map(r=>r[1])).size+' subjects':(f.length-1)+' × '+(f[0].length-1);
const items=()=>Object.keys(fields());
function fileRow(k){
  const [title,symbol]=fields()[k], f=files[k],optional=k==='covariates';
  const upload=icon('upload:'+k,f?'replace':'upload','Upload '+title);
  return `<div class="file">
    <div class="row"><span class="type ${k}">${ic(symbol)}</span><div class="name">${title}<small>${f?esc(fileName(k)):optional?'Optional':'Required'}</small></div></div>
    <span class="dims">${f?dim(k,f):'CSV / TSV'}</span>
    <span class="tag ${f?'':'empty'}">${f?ic('circle-check')+'Loaded':optional?'Optional':'Required'}</span>
    <div class="actions">${f?icon('view:'+k,'eye','Preview '+title)+(demo?icon('export:'+k,'download','Download '+title):icon('remove:'+k,'x','Remove '+title)):icon('template:'+k,'file-down','Example CSV')+upload}</div></div>`;
}
function threshold() {
  const tip='Select genes whose BH adjusted P value is at or below this threshold.';
  return `<div class="field"><label for="alpha" class="label">Gene <i>q</i> threshold <button type="button" data-act="tip:alpha" title="${tip}" aria-label="${tip}">${ic('circle-help')}</button></label>
    <div class="control">${icon('minus:alpha','minus','Lower threshold')}
      <input type="number" id="alpha" value="${params.alpha}" min="0" max="1" step="any" required>
      ${icon('plus:alpha','plus','Raise threshold')}
    </div></div>`;
}
function workspace(){
  return `<div class="title"><h1>New analysis</h1><div class="flex">
    ${running?btn('cancel','x','Cancel','secondary'):btn('reset','rotate-ccw','Reset','secondary')}
    <button id="run" class="btn primary" data-act="run" ${running?'disabled':''}>${running?ic('loader-circle','spin')+'Analyzing…':ic('play')+'Run analysis'}</button></div></div>
    ${error?'<div class="error" role="alert">'+esc(error)+'</div>':''}
    ${demo?'':'<p class="upload-warning">Local processing · Input files stay in this browser.</p>'}
    <div class="work"><section class="panel settings">
    <div class="panelhead"><h2>${ic('sliders-horizontal')}Model settings</h2><span class="release">v2.0</span></div>
    <div class="cap">Random effect structure</div>
    <div class="models">${Object.entries(models()).map(([k,[name,sym]])=>`<button data-act="model:${k}" aria-pressed="${params.model===k}" class="model ${params.model===k?'selected':''}">${ic(sym)}${name}</button>`).join('')}</div>
    <div class="params">
      <div class="method"><span>Variance estimation</span><strong title="Brent optimization under the null model">Profile REML</strong></div>
      <div class="method"><span>Gene test</span><strong title="Equal weights across all cis-SNPs, followed by Benjamini–Hochberg correction">ACAT + BH</strong></div>
      ${threshold()}
    </div></section>
    <section class="panel data"><div class="panelhead"><h2>${ic('database')}Input data</h2>
    <div class="tabs"><button data-act="example" class="${demo?'on':''}" ${examples?'':'disabled'}>${ic('flask-conical')}Example data</button>
    <button data-act="custom" class="${demo?'':'on'}">${ic('upload')}Local files</button></div></div>
    <div class="files"><div class="file head"><span>Data file</span><span>Dimensions</span><span>Status</span><span>Actions</span></div>${items().map(fileRow).join('')}</div>
    <input type="file" hidden id="pick" accept=".csv,.tsv,.txt"></section></div>
    ${enrichment.settings(demo,running,params.model)}
    ${heatPanel()}`;
}
function heatPanel(){
  const keys=['expression','genotypes','structure','covariates'].filter(k=>files[k]&&(k!=='structure'||params.model!=='subject_ri'));
  if(!keys.length) return `<section class="panel preview emptybox">${ic('table-2')}No matrices loaded<a href="#docs">Input formats${ic('arrow-right')}</a></section>`;
  if(!keys.includes(preview)) preview=keys[0];
  const g=preview==='genotypes';
  return `<section class="panel preview"><div class="panelhead"><div class="flex"><h2>${ic('grid-3x3')}Matrix preview${demo?'':' · first 100 rows'}</h2>
  <div class="select"><select aria-label="Matrix" id="matrix">${keys.map(k=>'<option value="'+k+'" '+(k===preview?'selected':'')+'>'+fields()[k][0]+'</option>').join('')}</select>${ic('chevron-down')}</div></div>
  <div class="row"><div class="scale"><b>${g?'Dosage':'Z-score'}</b>${g?'0':'−2'}<i></i>2</div>${icon('expand','maximize-2','Expand')}</div></div><canvas id="heat" aria-label="Heatmap"></canvas></section>`;
}
const colors=[[0,101,128],[83,182,192],[246,249,248],[247,183,134],[204,85,37]];
function color(x){
  const p=Math.min(3.999,Math.max(0,x+2)), a=Math.floor(p);
  return 'rgb('+colors[a].map((v,i)=>Math.round(v+(colors[a+1][i]-v)*(p-a))).join(',')+')';
}
function surface(el) {
  const w=el.clientWidth,h=el.clientHeight,d=Math.max(2,window.devicePixelRatio);
  el.width=w*d;el.height=h*d;
  const c=el.getContext('2d');c.scale(d,d);
  c.font='12px Segoe UI, Arial, sans-serif';c.fillStyle='#506278';
  return [c,w,h];
}
function tooltip(el,describe){
  el.onpointermove=e=>{
    const tip=$('#tooltip'),text=describe(e.offsetX,e.offsetY);
    tip.hidden=!text;
    if(!text)return;
    tip.textContent=text;
    tip.style.left=Math.max(3,Math.min(e.clientX+10,innerWidth-tip.offsetWidth-10))+'px';
    tip.style.top=(e.clientY>60?e.clientY-46:e.clientY+15)+'px';
  };
  el.onpointerleave=()=>$('#tooltip').hidden=true;
}
function heat(el,big=false){
  const [c,w,h]=surface(el), data=files[preview].data||files[preview], header=data[0], rows=data.slice(1);
  const ny=Math.min(header.length-1,big?28:10);
  const labelWidth=Math.max(...header.slice(1,ny+1).map(v=>c.measureText(v).width));
  const left=Math.max(68,Math.min(w*.43,184,labelWidth+13));
  const top=2,nx=Math.max(1,Math.min(rows.length,Math.floor((w-left)/9),big?140:80));
  const dx=(w-left-3)/nx,dy=(h-28)/ny;
  const indices=Array.from({length:nx},(_,i)=>nx===1?0:Math.round(i*(rows.length-1)/(nx-1)));
  for(let k=0;k<ny;k++){
    const vals=rows.map(r=>Number(r[k+1])),m=vals.reduce((a,v)=>a+v,0)/vals.length;
    const sd=Math.sqrt(vals.reduce((a,v)=>a+(v-m)**2,0)/vals.length)||1;
    c.fillStyle='#52647a';c.textAlign='right';c.fillText(header[k+1],left-9,top+dy*(k+.5)+4,left-10);
    indices.forEach((index,i)=>{
      c.fillStyle=color(preview==='genotypes'?(vals[index]-1)*2:(vals[index]-m)/sd);
      c.fillRect(left+i*dx,top+k*dy,Math.max(dx-.85,1),Math.max(dy-.85,1));
    });
  }
  c.fillStyle='#62748a';c.textAlign='center';
  const gap=Math.max(1,Math.ceil(67/dx));
  indices.forEach((index,i)=>{if(i%gap===0&&left+(i+.5)*dx<w-15)c.fillText(rows[index][0],left+(i+.5)*dx,h-6,50)});
  tooltip(el,(x,y)=>{
    const r=rows[indices[Math.floor((x-left)/dx)]],k=Math.floor((y-top)/dy)+1;
    return r&&k>0&&k<=ny?r[0]+'  ·  '+header[k]+'  ·  '+r[k]:'';
  });
}

function resultPage(){
  const heading='Results';
  if(!result)return `<div class="title"><h1>${heading}</h1></div><section class="panel emptybox">${ic('chart-no-axes-combined')}${running?'Analysis in progress…':'No results yet'}${btn('back','arrow-left','Analysis')}</section>`;
  const {genes,params:p,seconds}=result, discovered=genes.filter(x=>x.eGene).length;
  const stats=[['eGenes detected',discovered],['Tested genes',genes.length],['cis-SNP–gene pairs',genes.reduce((a,x)=>a+x.n_cis,0).toLocaleString()],['Model runtime',seconds.toFixed(2)+' s']];
  return `<div class="title"><h1>${heading}</h1><div class="flex">${btn('json','file-json','Run details','secondary')}${btn('csv','download','Export CSV','primary')}</div></div>
   <div class="cap runmeta">${models()[p.model][0]} · ${result.cohort||'Local files'} · Profile REML · ACAT + BH · q ≤ ${p.alpha}</div>
   <div class="stats panel">${stats.map(([k,v])=>'<div>'+k+'<strong>'+v+'</strong></div>').join('')}</div>
   ${figures.panels()}
   ${enrichment.panel(result)}
   <section class="panel result"><div class="panelhead"><div class="row"><h2>${ic('table-2')}Gene results</h2>
   <div class="tabs"><button data-act="viewResults:associations" class="${view==='associations'?'on':''}">Associations</button><button data-act="viewResults:variance" class="${view==='variance'?'on':''}">Variance components</button></div></div>
   <div class="flex"><label><input type="checkbox" id="only" ${only?'checked':''}>eGenes only</label>
   <input type="search" id="search" placeholder="Gene or SNP ID" value="${esc(filter)}"></div></div>
   <div class="scroll" id="table"></div><div class="bar"><span id="count"></span>${btn('back','arrow-left','Analysis')}</div></section>`;
}
function table(){
  const pos=result.genes[0].chromosome?{chromosome:'Chr'}:{};
  if(result.genes[0].lead_position)pos.lead_position='Position (bp)';
  const cols=view==='variance'
    ?{gene_id:'Gene ID',lambda:'λ',sigma_u2:'Random variance',sigma_e2:'Residual variance',reml_status:'REML fit',df:'df',gene_q:'Gene q',eGene:'eGene'}
    :{gene_id:'Gene ID',lead_snp:'Lead SNP',...pos,n_cis:'cis-SNPs',lead_p:'Lead P',gene_p:'ACAT P',gene_q:'Gene q',eGene:'eGene'};
  const rows=result.genes.filter(g=>(!only||g.eGene)&&[g.gene_id,g.lead_snp].some(x=>x.toLowerCase().includes(filter.toLowerCase())));
  rows.sort((a,b)=>(reverse?-1:1)*(typeof a[sort]==='string'?a[sort].localeCompare(b[sort]):a[sort]-b[sort]));
  const pages=Math.max(1,Math.ceil(rows.length/200));
  pageNo=Math.min(pageNo,pages-1);
  const fmt=v=>v===Infinity?'∞':typeof v==='boolean'?(v?'<span class="tag">eGene</span>':'—'):typeof v==='number'&&!Number.isInteger(v)?v.toPrecision(5):esc(v);
  $('#table').innerHTML='<table><thead><tr>'+Object.entries(cols).map(([k,label])=>`<th><button data-act="sort:${k}">${label}${ic(k!==sort?'arrow-up-down':reverse?'arrow-down':'arrow-up')}</button></th>`).join('')+'</tr></thead><tbody>'+rows.slice(pageNo*200,pageNo*200+200).map(g=>'<tr>'+Object.keys(cols).map(k=>'<td>'+fmt(g[k])+'</td>').join('')+'</tr>').join('')+'</tbody></table>';
  $('#count').innerHTML=rows.length+' / '+result.genes.length+' genes'+(pages>1?' '+icon('prev','chevron-left','Previous page')+' '+(pageNo+1)+' / '+pages+' '+icon('next','chevron-right','Next page'):'');
  if(pages>1){
    $('[data-act=prev]').disabled=pageNo===0;
    $('[data-act=next]').disabled=pageNo===pages-1;
  }
  lucide.createIcons();
}
function docs(){
  return `<div class="title"><h1>Documentation</h1>${btn('back','arrow-left','Analysis')}</div>
  <section class="panel doc"><h2>${ic('book-open')}Simulated examples</h2>
  <p>All three examples use human gene symbols with simulated expression, genotypes, sample structure and variant positions. Each example has 120 genes and four variants per gene. These are demonstrations, not study findings. Each run refits the model before testing enrichment.</p>
  <p>For publication, check your study design and compare results with a validated reference workflow.</p></section>
  <section class="panel doc"><h2>${ic('files')}Input formats</h2>
  <p>Use CSV or TSV files with column headers, unique IDs and no missing values. Files are matched by ID, not row order. Use letters A–Z, digits, underscores, dots, colons or hyphens for IDs. File templates contain simulated measurements, not study data.</p>
  <h3>1. ${fields().expression[0]}</h3><p><code>sample_id,Gene001,Gene002,…</code> One row per observation, one column per gene. Supply normalized continuous expression.</p>
  <h3>2. ${fields().genotypes[0]}</h3><p><code>subject_id,rs1,rs2,…</code> One row per donor for subject RI. For kinship and low rank, use sample_id instead. SNP dosages must be 0–2 with non-zero variance.</p>
  <h3>3. ${fields().cis[0]}</h3><p><code>gene_id,snp_id,chromosome,position</code> List unique candidate pairs, with at least one SNP per gene. Define cis windows before import. The last two columns are optional. Supply one chromosome per gene and the 1-based position of each SNP in bp.</p>
  <p>Chromosome blocks have equal width. Lead positions are scaled within each observed chromosome range. Without position, points follow gene order. Without chromosome, charts use gene index and group counts by the number of cis-SNPs. Example locations are synthetic.</p>
  <h3>4. Random effect structure</h3>
  <p><b>Subject RI</b> · <code>sample_id,subject_id</code> Map repeated observations to donors.</p>
  <p><b>Kinship</b> · <code>sample_id,S001,S002,…</code> Symmetric positive semidefinite K with sample IDs as column names.</p>
  <p><b>Low rank</b> · <code>sample_id,U1,U2,…</code> Provide a factor matrix U for K = UUᵀ.</p>
  <h3>5. ${fields().covariates[0]}</h3><p><code>sample_id,age_z,batch,…</code> Optional numeric fixed effects with full column rank. An intercept is added automatically.</p></section>
  <section class="panel doc"><h2>${ic('book-open')}Statistical analysis</h2>
  <p>Version 2.0 fits a separate null model for each gene by profile REML. Brent optimization searches the variance ratio λ from 0 to 10,000 (tolerance 0.00002). Subject sums, a kinship eigendecomposition or the Woodbury identity are reused in the covariance weighted scan.</p>
  <p>Lead P is the smallest nominal two sided SNP P value (approximate t reference with n − rank(X) − 1 degrees of freedom). ACAT P combines all cis-SNP P values for that gene with equal weights. Gene q is the Benjamini–Hochberg adjusted ACAT P value across all tested genes. A gene is selected when q ≤ the specified threshold. Filtering the results table does not change the tests.</p>
  <p>Variance components report λ = σ²u / σ²e, the random and residual variances, and the fit status. A zero random variance is reported as zero_random. For eligible kinship matrices, zero_residual indicates a pure kinship fit (λ = Inf). Review upper_bound estimates at λ = 10,000. Other estimates are interior.</p>
  <p>CSV names follow the R implementation: lead_p, gene_p, bh_adjusted_p (also gene_q), eGene, sigma_u2 and sigma_e2. Model runtime includes input validation and fitting but excludes engine loading and enrichment. Browser and R floating point results can differ slightly. <a class="code-link" href="./LMM_eGene.R" download>Download LMM_eGene.R</a></p></section>
  <section class="panel doc"><h2>${ic('shield-check')}Limits and data handling</h2>
  <p>No preset gene, SNP, pair, sample or input file size limits. Files are read in chunks. Numeric matrices, cis indices, intermediate products and outputs must still fit in browser memory. Dense kinship models require extra memory and computation. Use a current browser with WebAssembly, Web Workers and gzip decompression.</p>
  <p>Analysis runs in this tab. The browser retrieves site assets and the selected species reference from the static host. Matrices and annotation files are never submitted. Automatic enrichment sends selected and tested gene IDs and organism to g:Profiler only with your permission. Local modes keep gene lists on this device. Export results before refreshing or closing the tab.</p>
  <h3>Functional enrichment</h3><p>Select an organism and GO + KEGG (automatic) for online enrichment without a file. Supported databases and identifier mappings vary by species. No data are sent to g:Profiler without approval. Do not share confidential identifiers. Built-in GO snapshots load on demand. For other AnnotationHub organisms, download the linked OrgDb SQLite file and select it locally. Use Entrez IDs or unambiguous symbols; Ensembl and other identifiers depend on the database. For GO + KEGG (local GMT), supply an authorized tab-delimited GMT file with a pathway ID, title and member IDs per row. For any species, provide CSV or TSV with <code>gene_id,category,term_id,term_name</code>. Use GO_BP, GO_MF, GO_CC or KEGG. Include annotations for all tested genes, not just selected eGenes. The optional OrgDb download opens the provider site without sending gene IDs. This browser implementation does not run R or clusterProfiler.</p>
  <p><a href="./NOTICES.txt" target="_blank" rel="noopener">Data sources and software credits</a></p></section>`;
}

function renderStatus(){
  const el=$('#status');
  el.className=status.failed?'failed':status.version&&!status.busy?'ready':'';
  el.textContent=status.failed?'Engine offline':running||status.busy?'Running':status.version?'Local engine':'Starting…';
  el.title=status.version||'';
}
function ping(){
  status=typeof WebAssembly==='object'&&typeof Worker==='function'&&location.protocol!=='file:'?{version:'Browser · WebAssembly'}:{failed:true};
  renderStatus();
}
function render(){
  const page=route();
  const tabs={analysis:['Analysis','panels-top-left'],results:['Results','chart-no-axes-combined'],docs:['Documentation','book-open']};
  $('#nav').innerHTML=Object.entries(tabs).map(([k,[name,sym]])=>`<a class="${k===page?'active':''}" href="#${k}">${ic(sym)}${name}</a>`).join('');
  document.title='LMM-eGene | '+tabs[page][0];
  $('#tooltip').hidden=true;
  renderStatus();
  main.innerHTML=page==='docs'?docs():page==='results'?resultPage():workspace();
  if(running) main.querySelectorAll('.work button,.work input,.title button:not([data-act="cancel"])').forEach(x=>x.disabled=true);
  if($('#table'))table();
  lucide.createIcons();draw();
}
function draw(){
  if($('#heat'))heat($('#heat'));
  if($('.figures'))figures.draw();
  if($('#expanded'))heat($('#expanded'),true);
}
function save(name,data,type='text/csv'){
  const a=document.createElement('a');
  a.href=URL.createObjectURL(new Blob([data],{type}));a.download=name;a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),2000);
}
function csv(name,data){
  save(name,Papa.unparse(data,{escapeFormulae:/^[=+@\t\r]|^-[^0-9.]/}));
}
function openView(key){
  const f=files[key]?.data||files[key],big=key==='expand';
  const section=big?'<canvas id="expanded" style="height:60vh"></canvas>':`<div class="scroll"><table><thead><tr>${f[0].slice(0,50).map(v=>'<th>'+esc(v)+'</th>').join('')}</tr></thead><tbody>${f.slice(1,101).map(r=>'<tr>'+r.slice(0,50).map(v=>'<td>'+esc(v)+'</td>').join('')+'</tr>').join('')}</tbody></table></div><div class="bar">Preview (up to 100 rows × 50 columns)${demo?btn('export:'+key,'download','Download CSV'):''}</div>`;
  dialog.innerHTML=`<div class="panelhead"><h2>${fields()[big?preview:key][0]}</h2>${icon('close','x','Close')}</div>${section}`;
  lucide.createIcons();dialog.showModal();if(big)draw();
}
function pick(k){
  const input=$('#pick');
  input.value='';
  input.onchange=async()=>{
    const f=input.files[0];if(!f)return;
    try{
      const info=await localJob('preview',f),a=info.data;
      const first=k==='cis'?'gene_id':k==='genotypes'&&params.model==='subject_ri'?'subject_id':'sample_id';
      if(a[0][0]!==first)throw Error('First column must be '+first);
      if(input!==$('#pick')||running)return;
      names[k]=f.name;files[k]={file:f,...info};error='';
    }catch(e){error=e.message}
    render();
  };
  input.click();
}
async function run(){
  if(running)return;
  if(!Number.isFinite(params.alpha)||params.alpha<=0||params.alpha>=1){
    notice('Enter a q threshold strictly between 0 and 1.');
    $('#alpha').focus();return;
  }
  const missing=items().filter(k=>k!=='covariates'&&!files[k]);
  if(missing.length){error='Missing files: '+missing.map(k=>fields()[k][0]).join(', ');render();return}
  error='';running=true;render();
  try{
    const annotation=await enrichment.prepare(demo,params.model);
    const data=await localJob('scan',{...params,files:Object.fromEntries(Object.entries(files).map(([k,v])=>[k,v.file||v]))});
    result={...data,params:{...params},demo,cohort:demo?cohorts[params.model]:null,annotation};
    pageNo=0;view='associations';filter='';only=false;reverse=false;sort='gene_q';
    location.hash='results';
  }catch(e){error=e.message;location.hash='analysis'}
  finally{running=false;ping();render();window.scrollTo(0,0)}
}
let timer,custom;
function notice(s){
  const el=$('#notice');el.textContent=s;el.hidden=false;
  clearTimeout(timer);timer=setTimeout(()=>el.hidden=true,3800);
}
function actions(e){
  const target=e.target.closest('[data-act]');if(!target)return;
  const [a,k]=target.dataset.act.split(':');
  if(a==='back'){location.hash='analysis';return}
  if(a==='run')return run();
  if(a==='cancel')return cancelScan?.();
  if(a==='close')return dialog.close();
  if(a==='zoom')return figures.zoom(k);
  if(a==='svg')return figures.download(k);
  if(a==='view')return openView(k);
  if(a==='expand')return openView('expand');
  if(a==='export')return csv(fields()[k][2]+'.csv',files[k]);
  if(a==='template')return csv(fields()[k][2]+'.csv',example(params.model)[k]);
  if(a==='tip')return notice(target.title);
  if(a==='viewResults'){
    view=k;pageNo=0;sort='gene_q';reverse=false;
    main.querySelectorAll('[data-act^="viewResults:"]').forEach(b=>b.classList.toggle('on',b===target));
    return table();
  }
  if(a==='csv')return csv('LMM-eGene_'+result.params.model+'.csv',result.genes.map(g=>g.lambda===Infinity?{...g,lambda:'Inf'}:g));
  if(a==='json'){
    const record={...result};
    if(result.annotation)record.annotation={species:result.annotation.species,mode:result.annotation.mode,keyType:result.annotation.keyType};
    return save('LMM-eGene_run.json',JSON.stringify(record,(_,v)=>v===Infinity?'Inf':v,2),'application/json');
  }
  if(a==='next'||a==='prev'){pageNo=Math.max(0,pageNo+(a==='next'?1:-1));table();$('.scroll#table').scrollTop=0;return}
  if(a==='sort'){pageNo=0;reverse=sort===k?!reverse:false;sort=k;return table()}
  if(running)return;
  if(a==='upload')return pick(k);
  if(a==='plus'||a==='minus'){
    const el=$('#'+k);
    const x=Number.isFinite(el.valueAsNumber)?el.valueAsNumber:initial.alpha;
    const next=x+(a==='plus'?.01:-.01);
    if(next>0&&next<1)el.value=params.alpha=Number(next.toPrecision(12));
    return;
  }
  if(a==='reset'){enrichment.reset();custom=null;params={...initial};demo=!!examples;names={};files=examples?.[params.model]||{};preview='expression'}
  if(a==='model'&&params.model!==k){
    const changeRI=[params.model,k].includes('subject_ri');
    params.model=k;
    if(demo)files=examples[k];else{delete files.structure;if(changeRI)delete files.genotypes}
  }
  if(a==='example'&&!demo&&examples){custom={files,names,model:params.model};demo=true;names={};files=examples[params.model];preview='expression'}
  if(a==='custom'&&demo){demo=false;files=custom?.model===params.model?custom.files:{};names=custom?.model===params.model?custom.names:{};preview='expression'}
  if(a==='remove')delete files[k];
  error='';render();
}
document.addEventListener('click',actions);
main.addEventListener('input',e=>{
  const el=e.target;
  if(el.type==='number')params[el.id]=el.valueAsNumber;
  if(el.id==='search'){pageNo=0;filter=el.value;table()}
  if(el.id==='only'){pageNo=0;only=el.checked;table()}
});
main.addEventListener('change',e=>{if(e.target.id==='matrix'){preview=e.target.value;render()}});
dialog.onclose=()=>{const tip=$('#tooltip');tip.hidden=true;document.body.append(tip);dialog.innerHTML=''};
window.addEventListener('resize',draw);
window.addEventListener('hashchange',()=>{dialog.close();render();window.scrollTo(0,0)});
async function init(){
  examples=Object.fromEntries(Object.keys(cohorts).map(model=>[model,example(model)]));
  demo=!!examples;
  files=examples?.[params.model]||{};
  render();
}
init();ping();
