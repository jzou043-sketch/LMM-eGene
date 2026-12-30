'use strict';
let cancelScan;
function localJob(task,job){
  return new Promise((resolve,reject)=>{
    if(location.protocol==='file:')throw Error('Open the published website, not the local HTML file.');
    const worker=new Worker('./worker.js?rev=acat-consent');
    function finish(error,value){
      worker.terminate();
      if(task==='scan')cancelScan=null;
      if(error)reject(Error(/allocation failed|invalid typed array|out of memory/i.test(error)?'Not enough browser memory. Try fewer input columns or a device with more RAM.':error));else resolve(value);
    }
    if(task==='scan')cancelScan=()=>finish('Analysis cancelled.');
    worker.onerror=e=>finish(e.message||'Could not start the analysis engine.');
    worker.onmessage=({data})=>{
      if('progress' in data){
        const status=document.querySelector('#status');
        if(status)status.textContent=typeof data.progress==='number'?'Running '+data.progress+'%':data.progress;
      }else finish(data.error,data.result);
    };
    worker.postMessage({task,job});
  });
}
