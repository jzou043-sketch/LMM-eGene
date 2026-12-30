'use strict';
const papa=require('papaparse');
const categories=['GO BP','GO MF','GO CC','KEGG'];
const versions={hsa:'org.Hs.eg.db 3.22.0',mmu:'org.Mm.eg.db 3.22.0',rno:'org.Rn.eg.db 3.21.0'};
const need=(ok,message)=>{if(!ok)throw Error(message)};
const clean=s=>s.trim().replace(/^(ENS[A-Z]*G\d+)\.\d+$/,'$1');
function reference(text){
  const [index,terms]=text.split('\n\n');
  const map=new Map();
  for(const line of index.split('\n')){
    const [id,...aliases]=line.split('\t');
    map.set(id,id);
    for(const name of aliases)if(name&&!/^\d+$/.test(name))
      map.set(name,map.has(name)&&map.get(name)!==id?null:id);
  }
  return {map,terms:terms.split('\n')};
}

function logTail(N){
  const fact=[0];
  for(let i=1;i<=N;i++)fact.push(fact[i-1]+Math.log(i));
  const choose=(n,k)=>fact[n]-fact[k]-fact[n-k];
  return (n,m,k)=>{
    if(k<=Math.max(0,n+m-N))return 0;
    const terms=[];
    for(let i=k;i<=Math.min(n,m);i++)
      terms.push(choose(m,i)+choose(N-m,n-i)-choose(N,n));
    const max=Math.max(...terms);
    return Math.min(0,max+Math.log(terms.reduce((s,x)=>s+Math.exp(x-max),0)));
  };
}
function hypergeom(N,foreground,sets){
  const fg=new Set(foreground),tail=logTail(N);
  const logp=sets.map(set=>tail(fg.size,set.length,set.filter(id=>fg.has(id)).length));
  const p=logp.map(x=>Math.exp(x)),bh=[];
  let prev=1;
  const order=p.map((_,i)=>i).sort((a,b)=>p[a]-p[b]);
  for(let i=order.length-1;i>=0;i--){
    const j=order[i];prev=Math.min(prev,p[j]*order.length/(i+1));bh[j]=prev;
  }
  return {p,bh,score:logp.map(x=>-x/Math.LN10),engine:'Local hypergeometric test'};
}
function customReference(text,genes){
  const wanted=new Set(genes.map(g=>g.gene_id.trim()));
  const map=new Map(), groups=new Map();
  let header=false;
  papa.parse(text,{skipEmptyLines:'greedy',delimiter:text.split('\n',1)[0].includes('\t')?'\t':',',
    step({data,errors}){
      need(!errors.length&&data.length===4,'Expected four annotation columns: gene_id, category, term_id, term_name.');
      const fields=data.map(x=>x.trim());
      if(!header){
        need(fields.join(',')==='gene_id,category,term_id,term_name','Expected header: gene_id,category,term_id,term_name.');
        header=true;return;
      }
      const [gene,group,id,name]=fields,category=group.replace('_',' ');
      need(fields.every(x=>x&&!/[\r\n\t]/.test(x))&&categories.includes(category),'Use GO_BP, GO_MF, GO_CC or KEGG and fill every field.');
      if(!wanted.has(gene))return;
      if(!map.has(gene))map.set(gene,'id'+map.size);
      if(!groups.has(id))groups.set(id,[category,id,name]);
      const entry=groups.get(id);
      need(entry[0]===category&&entry[2]===name,'Conflicting category or name for annotation term '+id);
      entry.push(map.get(gene));
    }});
  need(map.size,'No gene IDs matched the custom annotations. Check exact IDs, including versions.');
  return {map,terms:Array.from(groups.values(),row=>row.join('\t'))};
}
function analyze({genes,species,extra='',mode,source,text,dbLabel}){
  if(mode==='kegg'){
    const members=[];
    for(const line of extra.split(/\r?\n/)){
      if(!line.trim()||line.startsWith('#'))continue;
      const [id,title,...genes]=line.split('\t');
      need(id?.trim()&&title?.trim()&&genes.length,'Expected tab-separated GMT: pathway ID, name, gene IDs.');
      for(const gene of genes)if(gene.trim())members.push([gene,'KEGG',id,title]);
    }
    need(members.length,'The GMT file is empty.');
    extra=papa.unparse([['gene_id','category','term_id','term_name'],...members]);
  }
  const custom=mode==='custom'||mode==='kegg';
  const {map,terms}=custom?customReference(extra,genes):reference(text);
  if(extra&&!custom){
    let count=0;
    for(const line of extra.split(/\r?\n/)){
      if(!line.trim()||line.startsWith('#'))continue;
      const [id,title,...raw]=line.split('\t');
      need(id.trim()&&title?.trim()&&raw.length,'Expected GMT: pathway ID, name and gene IDs separated by tabs.');
      const ids=raw.map(s=>map.get(clean(s))).filter(Boolean);
      if(ids.length)count++;
      terms.push(['KEGG',id.trim(),title.trim(),...ids].join('\t'));
    }
    need(count>0,'No KEGG members matched the selected organism.');
  }
  const bg=new Map(),fg=new Set(),unmatched=[];
  for(const {gene_id,eGene} of genes){
    const id=map.get(custom?gene_id.trim():clean(gene_id));
    if(!id)unmatched.push(gene_id);
    // Retain unannotated tested genes as unique keys, as in the manuscript.
    const key=id||'unmapped:'+gene_id;
    if(!bg.has(key)||eGene)bg.set(key,gene_id);
    if(eGene)fg.add(key);
  }
  const N=bg.size,n=fg.size,sets=[];
  const number=new Map(Array.from(bg.keys(),(key,i)=>[key,i+1]));
  need(unmatched.length<genes.length,'No matching IDs. Check the organism, gene symbols, Ensembl or Entrez IDs.');
  need(n>0&&n<N,'Enrichment requires selected and unselected genes.');
  const rows=[],seen=new Set();
  for(const line of terms){
    const [category,term_id,term,...members]=line.split('\t');
    need(!seen.has(term_id),'Duplicate term ID: '+term_id);
    seen.add(term_id);
    const inBg=Array.from(new Set(members.filter(id=>bg.has(id))));
    const m=inBg.length;
    if(m<5||m>500)continue;
    const hits=inBg.filter(id=>fg.has(id)).map(id=>bg.get(id));
    const k=hits.length;
    sets.push(inBg.map(id=>number.get(id)));
    rows.push({category,term_id,term,background_n:N,foreground_n:n,term_background_n:m,overlap_n:k,
      gene_ratio:k/n,fold_enrichment:(k/n)/(m/N),genes:hits.join(';')});
  }
  const stats=hypergeom(N,Array.from(fg,id=>number.get(id)),sets);
  rows.forEach((row,i)=>Object.assign(row,{p_value:stats.p[i],neg_log10_p:stats.score[i],BH_FDR:stats.bh[i]}));
  rows.sort((a,b)=>b.neg_log10_p-a.neg_log10_p||b.overlap_n-a.overlap_n||a.term_id.localeCompare(b.term_id));
  const details=mode==='kegg'?'Local KEGG GMT':custom?'Custom GO / KEGG':(dbLabel||versions[species])+'; GO.db 3.22.0; '+source;
  return {species,mode,engine:stats.engine,source:stats.engine+'; '+details,
    tested:genes.length,N,n,unmatched,rows};
}

module.exports=analyze;
module.exports.logTail=logTail;
