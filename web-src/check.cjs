'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const Papa=require('papaparse'),{execFileSync}=require('node:child_process');
const {engine,analyze}=require('./core.cjs');
const site=fs.existsSync('site/LMM_eGene.R')?'site':'..';
const example=require(path.resolve(site,'demo.js'));
const models=['subject_ri','kinship','lowrank'];
const root=fs.mkdtempSync(path.join(require('os').tmpdir(),'lmm-reference-'));
for(const model of models){
  const dir=path.join(root,model);
  fs.mkdirSync(dir);
  for(const [k,v] of Object.entries(example(model))){
    fs.writeFileSync(path.join(dir,k+'.csv'),Papa.unparse(v));
  }
}
console.log('Test data:',root);
execFileSync(process.env.RSCRIPT||'Rscript',['--vanilla','verify-acat.R',root],{stdio:'inherit',windowsHide:true});
const binary=fs.readFileSync(path.join(site,'scan.wasm'));
async function verify(){
  for(const model of models){
    const data=fs.readFileSync(path.join(root,model,'reference.csv'),'utf8');
    const ref=Papa.parse(data,{header:true,skipEmptyLines:true}).data;
    const files=example(model);
    const {genes}=analyze(await engine(binary),{model,alpha:.05,files});
    assert.equal(genes.length,ref.length);
    const errors={};
    for(const [i,g] of genes.entries()){
      const r=ref[i];
      for(const key of ['gene_id','lead_snp','reml_status','n_cis','df'])assert.equal(String(g[key]),r[key]);
      assert.equal(g.eGene,r.eGene==='TRUE');
      assert.equal(g.gene_q,g.bh_adjusted_p);
      for(const key of ['lambda','sigma_e2','sigma_u2','lead_p','gene_p','bh_adjusted_p']){
        const expected=r[key]==='Inf'?Infinity:Number(r[key]);
        const diff=g[key]===expected?0:Math.abs(g[key]-expected);
        errors[key]=Math.max(errors[key]||0,diff);
        assert.ok(diff<=1e-5*Math.max(1,expected),key+' '+model+' '+g.gene_id+' '+diff);
        if(key.endsWith('_p')&&expected>0)assert.ok(Math.abs(Math.log(g[key]/expected))<1e-4);
      }
    }
    console.log(model,genes.length,genes.filter(g=>g.eGene).length,errors);
    const one=example(model);
    one.cis=one.cis.filter((row,i)=>!i||i%4===1);
    const single=analyze(await engine(binary),{model,alpha:.01,files:one});
    for(const g of single.genes){
      assert.ok(Math.abs(g.lead_p-g.gene_p)<1e-12);
      assert.equal(g.eGene,g.gene_q<=.01);
    }
  }
}
verify().catch(e=>{console.error(e);process.exitCode=1});
