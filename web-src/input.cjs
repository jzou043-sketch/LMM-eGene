'use strict';
const Papa=require('papaparse');

// A CSV record is one line: embedded newlines are not valid in IDs or numeric fields.
function* lines(file){
  const reader=new FileReaderSync(), decoder=new TextDecoder('utf-8',{fatal:true});
  let tail='';
  const step=2**20;
  for(let at=0;at<file.size;at+=step){
    const block=reader.readAsArrayBuffer(file.slice(at,at+step));
    const text=tail+decoder.decode(block,{stream:at+step<file.size});
    let start=0,end;
    while((end=text.indexOf('\n',start))!==-1){
      const line=text.slice(start,end).trim();
      if(line)yield line;
      start=end+1;
    }
    tail=text.slice(start);
  }
  if(tail.trim())yield tail.trim();
}
function parse(line,delimiter){
  if(!line.includes('"'))return line.split(delimiter).map(x=>x.trim());
  const out=Papa.parse(line,{delimiter});
  if(out.errors.length||out.data.length!==1)throw Error('Invalid CSV quoting.');
  return out.data[0].map(x=>x.trim());
}
function table(file){
  const first=lines(file).next().value;
  if(!first)throw Error(file.name+': empty file.');
  const delimiter=first.includes('\t')?'\t':',';
  const header=parse(first,delimiter);
  if(header.length<2||header.includes(''))throw Error(file.name+': invalid header.');
  return {0:header,*rows(){
    let i=0;
    for(const line of lines(file)){
      if(!i++)continue;
      const row=parse(line,delimiter);
      if(row.length!==header.length||row.includes(''))throw Error(file.name+': missing fields or inconsistent width at record '+i);
      yield row;
    }
  }};
}
function preview(file){
  const t=table(file),data=[t[0].slice(0,50)];
  for(const row of t.rows()){
    data.push(row.slice(0,50));
    if(data.length===101)break;
  }
  if(data.length<2)throw Error('A header and data rows are required.');
  return {data,width:t[0].length-1};
}
function inputs(files){
  const out={};
  for(const [k,f] of Object.entries(files))out[k]=Array.isArray(f)?{0:f[0],*rows(){for(let i=1;i<f.length;i++)yield f[i]}}:table(f);
  return out;
}
module.exports={inputs,preview};
