'use strict';
const {inputs}=require('./input.cjs');
const {jStat}=require('jstat');
const need=(ok,msg)=>{if(!ok)throw Error(msg)};
const zeros=n=>new Float64Array(n);
const issues=['','Covariates must have full rank without an intercept column.',
  'Kinship matrix must be symmetric.','Kinship matrix must be positive semidefinite with a positive eigenvalue.',
  'Kinship covariance is not identifiable.','Donor effects are confounded with the covariates.',
  'Degenerate within-subject residual energy.','No identifiable low rank effect beyond the covariates.'];

async function engine(binary,progress=()=>{}){
  const unsupported=()=>52;
  const {instance}=await WebAssembly.instantiate(binary,{
    env:{progress},
    wasi_snapshot_preview1:{fd_close:unsupported,fd_seek:unsupported,fd_write:unsupported,poll_oneoff:unsupported}
  });
  instance.exports._initialize();
  return instance.exports;
}

// The worker owns a fresh WASM instance for each analysis. Memory growth
// detaches earlier views, so keep offsets only across calls into the kernel.
function buffer(wasm){
  const {memory,malloc}=wasm;
  function allocate(count,bytes=8){
    need(Number.isSafeInteger(count)&&count>0&&count*bytes<2**32,'Matrix exceeds browser memory.');
    const ptr=malloc(count*bytes)>>>0;
    need(ptr,'Out of memory.');
    return ptr;
  }
  function doubles(cols){
    if(!cols?.length)return 0;
    const m=cols[0].length,ptr=allocate(m*cols.length);
    const dest=new Float64Array(memory.buffer,ptr,m*cols.length);
    cols.forEach((v,i)=>dest.set(v,i*m));
    return ptr;
  }
  function ints(arr){
    if(!arr)return 0;
    const ptr=allocate(arr.length,4);
    new Int32Array(memory.buffer,ptr,arr.length).set(arr);
    return ptr;
  }
  return {allocate,doubles,ints};
}
function validateIds(ids){
  need(new Set(ids).size===ids.length&&ids.every(x=>/^[\w.:-]+$/.test(x)),'IDs must be unique and use letters, digits, periods, colons, underscores or hyphens.');
}
function align(table,ids,name){
  validateIds(table[0]);
  const rows=new Map();let count=0;for(const row of table.rows()){rows.set(row[0],row);count++}
  need(rows.size===ids.length&&count===ids.length&&ids.every(x=>rows.has(x)),name+': check for duplicate, missing or mismatched IDs.');
  return ids.map(x=>rows.get(x));
}
function num(x){
  const a=Number(x);
  need(Number.isFinite(a)&&Math.abs(a)<1e12&&String(x).trim()!=='','Numeric fields must contain finite numbers.');
  return a;
}
function columns(table,ids,name){
  validateIds(table[0]);
  const idx=new Map(ids.map((id,i)=>[id,i])),dosage=name==='Genotypes';
  const cols=table[0].slice(1).map(()=>dosage?new Uint8Array(ids.length):zeros(ids.length));
  for(const row of table.rows()){
    const at=idx.get(row[0]);
    need(at!==undefined,name+': duplicate or unknown ID '+row[0]);
    idx.delete(row[0]);
    for(let j=0;j<cols.length;j++){
      const a=num(row[j+1]);
      if(dosage){
        need(a>=0&&a<=2,'Dosage must be between 0 and 2.');
        if(!Number.isInteger(a)&&cols[j] instanceof Uint8Array)cols[j]=Float64Array.from(cols[j]);
      }
      cols[j][at]=a;
    }
  }
  need(!idx.size,name+': missing IDs.');
  return cols;
}
function analyze(wasm,{files,model,alpha},progress=()=>{}){
  const start=performance.now();
  const {expression:E,genotypes:G,structure:S,cis:C,covariates:X}=inputs(files);
  const ri=model==='subject_ri',kin=model==='kinship';
  progress('Reading matrices');
  const samples=Array.from(E.rows(),r=>r[0]),n=samples.length,genes=E[0].slice(1),ng=genes.length;
  validateIds(samples);
  need(ng>0,'Provide at least one expression trait.');
  need(alpha>0&&alpha<1,'The q value threshold must be between 0 and 1.');
  const fixed=[zeros(n).fill(1),...(X?columns(X,samples,'Covariates'):[])],df=n-fixed.length-1;
  need(df>0,'Too few observations for this design.');
  const Y=columns(E,samples,'Expression');
  let units=samples,ids,K,U;
  if(ri){
    need(S[0].join(',')==='sample_id,subject_id','Expected sample_id,subject_id.');
    const donors=align(S,samples,'Subjects').map(r=>r[1]);
    units=Array.from(new Set(donors)).sort();
    validateIds(units);
    need(units.length>=2&&units.length<n,'Supply at least two subjects with repeated measurements.');
    const idMap=new Map(units.map((x,i)=>[x,i]));
    ids=donors.map(d=>idMap.get(d));
  }else if(kin){
    progress('Reading kinship matrix');
    need(S[0].length===n+1&&samples.every(x=>S[0].includes(x)),'Kinship columns must match the sample IDs.');
    const columnsK=columns(S,samples,'Kinship'),indices=new Map(S[0].slice(1).map((x,i)=>[x,i]));
    K=samples.map(x=>columnsK[indices.get(x)]);
  }else{
    need(model==='lowrank','Unknown model.');
    U=columns(S,samples,'Factors');
  }
  const m=units.length,Z=columns(G,units,'Genotypes');
  for(const z of Z)need(z.every(x=>x>=0&&x<=2)&&z.some(x=>x!==z[0]),'All SNPs must vary and have dosages between 0 and 2.');
  need(['gene_id,snp_id','gene_id,snp_id,chromosome','gene_id,snp_id,chromosome,position'].includes(C[0].join(',')),'Check the cis-SNP map header.');
  progress('Indexing cis pairs');
  const variants=new Map(G[0].slice(1).map((x,i)=>[x,i]));
  const pairs=new Map(genes.map(g=>[g,{indices:[]}]));
  const chrom=[],pos=[];
  for(const [gene,snp,chr,bp] of C.rows()){
    const list=pairs.get(gene),i=variants.get(snp),chromosome=chr==null?undefined:String(chr).replace(/^chr/i,'');
    need(list&&i!==undefined,'Unknown cis-SNP pair: '+gene+', '+snp);
    if(chr!=null)need(/^[\w.-]+$/.test(chromosome)&&(!list.indices.length||list.chromosome===chromosome),'Supply a single chromosome per gene.');
    if(bp!=null)need(Number.isSafeInteger(+bp)&&+bp>0,'Positions must be positive integer base pairs.');
    need(chrom[i]===undefined||(chrom[i]===chromosome&&pos[i]===(bp==null?undefined:+bp)),'Inconsistent position for '+snp);
    chrom[i]=list.chromosome=chromosome;
    pos[i]=bp==null?undefined:+bp;
    list.indices.push(i);
  }
  const offsets=new Int32Array(ng+1);
  genes.forEach((gene,j)=>{
    const list=pairs.get(gene).indices;
    need(list.length,'Missing cis-SNPs for '+gene);
    need(new Set(list).size===list.length,'Duplicate cis-SNP pair for '+gene);
    need(offsets[j]+list.length<2147483647,'Too many cis pairs for the analysis engine.');
    offsets[j+1]=offsets[j]+list.length;
  });
  const count=offsets[ng],index=new Int32Array(count);
  genes.forEach((gene,j)=>index.set(pairs.get(gene).indices,offsets[j]));
  const {allocate,doubles,ints}=buffer(wasm);
  const starts=ints(offsets),fit=allocate(4*ng),nominal=allocate(count);
  const acat=allocate(ng),lead=allocate(ng,4);
  progress(kin?'Decomposing kinship matrix':'Fitting Profile REML');
  const rc=wasm.compute(ri?0:kin?1:2,n,fixed.length,ng,m,Z.length,U?.length||0,
    doubles(fixed),doubles(Y),doubles(Z),doubles(K||U),ints(ids),starts,ints(index),fit,nominal);
  need(rc===0,issues[rc]||'Profile REML failed.');
  const values=(ptr,n)=>new Float64Array(wasm.memory.buffer,ptr,n);
  const ps=values(nominal,count),est=values(fit,ng*4);
  progress('Combining SNP tests');
  for(let j=0;j<ng;j++){
    if(!(est[j]>=0&&Number.isFinite(est[j+ng])&&Number.isFinite(est[j+2*ng])&&Number.isFinite(est[j+3*ng])))
      throw Error('Profile REML failed for '+genes[j]);
    for(let k=offsets[j];k<offsets[j+1];k++){
      if(!Number.isFinite(ps[k])||Math.abs(ps[k])>1.000001)throw Error('Unstable association for '+genes[j]+': check collinearity and residual variance.');
      const r=Math.min(1,Math.abs(ps[k])),t2=r*r*df/Math.max(1e-15,1-r*r);
      // Two-sided Student t probability, evaluated in the smaller tail.
      ps[k]=t2<1 ? 1-jStat.ibeta(t2/(df+t2),.5,df/2) : jStat.ibeta(df/(df+t2),df/2,.5);
      need(ps[k]>=0&&ps[k]<=1,'Failed to compute nominal probability.');
    }
  }
  wasm.combine(ng,starts,nominal,acat,lead);
  const best=new Int32Array(wasm.memory.buffer,lead,ng),geneP=values(acat,ng);
  const rows=genes.map((gene_id,j)=>{
    const i=best[j]-1,idx=index[i],lambda=est[j];
    need(geneP[j]>=0&&geneP[j]<=1,'ACAT failed for '+gene_id);
    return {gene_id,n_cis:offsets[j+1]-offsets[j],lambda,sigma_e2:est[j+ng],sigma_u2:est[j+2*ng],
      reml_status:lambda===0?'zero_random':lambda===Infinity?'zero_residual':lambda===10000?'upper_bound':'interior',
      df,lead_snp:G[0][idx+1],lead_p:ps[i],gene_p:geneP[j],chromosome:chrom[idx],lead_position:pos[idx]};
  });
  const ordered=rows.slice().sort((a,b)=>a.gene_p-b.gene_p);
  let adjusted=1;
  for(let i=ng-1;i>=0;i--){
    const gene=ordered[i];
    adjusted=Math.min(adjusted,ng/(i+1)*gene.gene_p);
    gene.gene_q=gene.bh_adjusted_p=adjusted;
    gene.eGene=adjusted<=alpha;
  }
  return {genes:rows,seconds:(performance.now()-start)/1000,version:'LMM-eGene WebAssembly 2.0',method:'Profile REML + ACAT + BH'};
}
module.exports={engine,analyze};
