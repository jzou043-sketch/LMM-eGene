'use strict';
const {analyze,engine}=require('./core.cjs'),enrich=require('./ora.cjs');
const {preview}=require('./input.cjs');
async function asset(path){
  const res=await fetch('./'+path);
  if(!res.ok)throw Error('Cannot load '+path+'. Check the published files.');
  return res;
}
async function unpack(path){
  const r=await asset(path);
  return new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).text();
}
async function run({task,job}){
  if(task==='preview')return preview(job);
  if(task==='scan'){
    const binary=await (await asset('scan.wasm?rev=acat')).arrayBuffer();
    const update=progress=>postMessage({progress});
    const wasm=await engine(binary,update);
    return analyze(wasm,job,update);
  }
  let text,dbLabel;
  if(job.mode!=='custom'&&job.mode!=='kegg'){
    importScripts('./catalog.js');
    if(!Object.hasOwn(organisms,job.species))throw Error('Invalid annotation source.');
    const ref=organisms[job.species];
    if(job.mode==='online')return require('./online.cjs')(job,ref);
    dbLabel=ref.latin+' · '+(ref.hub||ref.pkg+(job.species==='rno'?' 3.21.0':' 3.22.0'));
    if(ref.builtin)text=await unpack(job.species+'.bin');
    else if(ref.hub&&job.db){
      importScripts('./sql-wasm.js');
      const sql=await initSqlJs({wasmBinary:await (await asset('sql-wasm.wasm')).arrayBuffer()});
      const labels=JSON.parse(await unpack('go-labels.bin'));
      text=require('./orgdb.cjs')(sql,new Uint8Array(await job.db.arrayBuffer()),ref,labels);
    }else throw Error('No local GO database. Provide custom annotations.');
  }
  const report=enrich({...job,extra:job.gmt||'',text,dbLabel,source:job.mode==='gmt'?'Local KEGG GMT':'GO'});
  return {...report,simulation:job.simulation};
}
self.onmessage=({data})=>run(data).then(result=>postMessage({result})).catch(e=>postMessage({error:e instanceof WebAssembly.RuntimeError?'WASM computation failed. Check available memory and matrix dimensions.':e.message}));
