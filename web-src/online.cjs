'use strict';
const {logTail}=require('./ora.cjs');
const sources={'GO:BP':'GO BP','GO:MF':'GO MF','GO:CC':'GO CC',KEGG:'KEGG'};
const endpoint='https://biit.cs.ut.ee/gprofiler/api/gost/profile/';
function summarize(data,job,ref,payload){
  const meta=data?.meta;
  if(!Array.isArray(data?.result)||meta?.query_metadata?.organism!==ref.gp||meta.query_metadata.domain_scope!=='custom'||meta.query_metadata.significance_threshold_method!=='fdr')
    throw Error('Unexpected g:Profiler response. Check the selected organism and gene IDs.');
  const info=meta.genes_metadata||{};
  const rows=[],tails=new Map();
  const roots=new Set(['GO:0008150','GO:0003674','GO:0005575','KEGG:00000']);
  for(const term of data.result){
    const category=sources[term.source];
    if(!category||roots.has(term.native))continue;
    const {effective_domain_size:N,query_size:n,term_size:m,intersection_size:k}=term;
    if(![N,n,m,k].every(Number.isSafeInteger)||N<n||N<m||n<=0||m<=0||k>Math.min(n,m)||k<Math.max(0,n+m-N)||typeof term.p_value!=='number'||!(term.p_value>=0&&term.p_value<=1))
      throw Error('Invalid g:Profiler term counts. Check organism and identifiers.');
    if(m<5||m>500||!k)continue;
    if(!tails.has(N))tails.set(N,logTail(N));
    const logP=tails.get(N)(n,m,k);
    rows.push({category,term_id:term.native,term:term.name,background_n:N,foreground_n:n,term_background_n:m,
      overlap_n:k,gene_ratio:k/n,fold_enrichment:(k/n)/(m/N),p_value:Math.exp(logP),neg_log10_p:-logP/Math.LN10,
      gProfiler_FDR:term.p_value});
  }
  rows.sort((a,b)=>b.neg_log10_p-a.neg_log10_p||b.overlap_n-a.overlap_n||a.term_id.localeCompare(b.term_id));
  const warning=[];
  const missing=Object.keys(sources).filter(k=>!meta.result_metadata?.[k]?.number_of_terms);
  if(missing.length)warning.push('No source coverage reported for '+missing.join(', ')+'.');
  if(!rows.some(x=>x.category==='KEGG')&&!missing.includes('KEGG'))warning.push('No eligible KEGG terms were returned for this gene set.');
  if(!rows.some(x=>x.category!=='KEGG')&&missing.length<4)warning.push('No eligible GO terms were returned.');
  const first=data.result[0];
  if(!first)throw Error('No results from g:Profiler. Verify the organism and recognized gene identifiers.');
  if(first.effective_domain_size===first.query_size)throw Error('No mapped background genes outside the selected eGenes. Check IDs.');
  return {species:job.species,mode:'online',simulation:!!job.simulation,rows,
    source:'g:Profiler '+(meta.version||'')+' · '+ref.latin+' ('+ref.gp+')',
    input_background:payload.background.length,input_foreground:payload.query.length,
    N:first.effective_domain_size,n:first.query_size,
    unmatched:Array.isArray(info.failed)?info.failed:[],warning:warning.join(' ')};
}
module.exports=async function online(job,ref){
  if(!job.consent||!ref.gp)throw Error('Online enrichment requires consent and a supported organism.');
  const ids=job.genes.map(g=>g.gene_id.replace(/^(ENS[A-Z]*G\d+)\.\d+$/,'$1'));
  const query=[...new Set(ids.filter((_,i)=>job.genes[i].eGene))],background=[...new Set(ids)];
  if(!query.length||query.length>=background.length)throw Error('Distinct foreground and background gene IDs are required.');
  const payload={organism:ref.gp,query,background,domain_scope:'custom',sources:Object.keys(sources),
    all_results:true,no_evidences:true,significance_threshold_method:'fdr',numeric_ns:'ENTREZGENE_ACC'};
  let response;
  try{
    response=await fetch(endpoint,{method:'POST',credentials:'omit',referrerPolicy:'no-referrer',redirect:'error',
      headers:{'Content-Type':'application/json'},body:JSON.stringify(payload),signal:AbortSignal.timeout(90000)});
  }catch(e){
    throw Error('g:Profiler could not be reached. Check the network and retry or choose a local mode.');
  }
  if(!response.ok)throw Error('g:Profiler returned HTTP '+response.status+'. '+(response.status===429?'Retry later.':'Check the organism, gene identifiers and request size.'));
  return summarize(await response.json(),job,ref,payload);
};
