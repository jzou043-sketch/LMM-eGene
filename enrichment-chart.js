'use strict';
const enrichmentChart=(()=>{
  const groups=['GO BP','GO MF','GO CC','KEGG'];
  const escape=x=>String(x).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
  const colors=[[135,0,255],[0,21,255],[0,228,255],[41,255,147],[102,255,52],[255,244,0],[255,0,0]];
  function color(z){
    const x=Math.min(1,Math.max(0,z))*(colors.length-1),i=Math.min(colors.length-2,Math.floor(x));
    return 'rgb('+colors[i].map((c,k)=>Math.round(c+(colors[i+1][k]-c)*(x-i))).join(',')+')';
  }
  function top(report){
    return groups.map(group=>report.rows.filter(r=>r.category===group&&r.p_value<.05&&r.overlap_n>=3).slice(0,5));
  }
  function wrap(term,compact){
    const label=term.charAt(0).toUpperCase()+term.slice(1);
    const lines=[''];
    for(const word of label.match(compact?/\S{1,19}/g:/\S{1,42}/g)||[]){
      if(lines.at(-1).length+1+word.length>(compact?20:46))lines.push(word);
      else lines[lines.length-1]=(lines.at(-1)+' '+word).trim();
    }
    return lines;
  }
  function svg(report,compact=false){
    const panels=top(report),all=panels.flat();
    if(!all.length)return '';
    const peak=Math.max(...all.map(r=>100*r.gene_ratio));
    const step=[.01,.02,.05,.1,.2,.25,.5,1,2,2.5,5,10,20,25].find(v=>5*v>=peak*1.035)||25;
    const maxRatio=Math.min(100,step*5);
    const lo=Math.min(...all.map(r=>r.neg_log10_p)),hi=Math.max(lo+.01,...all.map(r=>r.neg_log10_p));
    const radius=(compact?7:11)/Math.sqrt(Math.max(...all.map(r=>r.overlap_n)));
    const left=compact?159:508,width=compact?210:504,full=compact?386:1130;
    const inset=peak/maxRatio>.95?(compact?8:12):0;
    const xAt=ratio=>left+(width-inset)*ratio;
    let y=compact?85:14,body='';
    const text=(x,y,t,size=16,anchor='end',weight=600,attr='')=>
      '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="'+size+'" font-weight="'+weight+'" '+attr+'>'+escape(t)+'</text>';
    const line=(x,y,X,Y)=>'<path d="M'+x+' '+y+' L'+X+' '+Y+'" stroke="#dfe7ed"/>';
    for(const [i,items] of panels.entries()){
      if((i===3&&['go','auto-go'].includes(report.mode))||(i!==3&&report.mode==='kegg'))continue;
      if(compact){body+=text(5,y+13,groups[i],16,'start',700);y+=21}
      const start=y,points=[];
      for(const r of items){
        const labels=wrap(r.term,compact),h=Math.max(26,labels.length*18+6),cy=y+h/2;
        body+=line(left,cy,left+width,cy);
        labels.forEach((label,j)=>{
          const attr=compact&&label.length>16?'textLength="143" lengthAdjust="spacingAndGlyphs"':label.length>41?'textLength="399" lengthAdjust="spacingAndGlyphs"':'';
          body+=text(left-(compact?9:14),cy+5+(j-(labels.length-1)/2)*18,label,compact?13:16,'end',600,attr);
        });
        points.push('<circle cx="'+xAt(r.gene_ratio*100/maxRatio)+'" cy="'+cy+'" r="'+radius*Math.sqrt(r.overlap_n)+'" fill="'+color((r.neg_log10_p-lo)/(hi-lo))+'"><title>'+escape(r.term+' | '+r.overlap_n+' / '+(r.foreground_n||report.n)+' | P = '+r.p_value.toPrecision(4)+(r.gProfiler_FDR!=null?' | g:Profiler FDR = '+r.gProfiler_FDR.toPrecision(4):' | BH FDR = '+r.BH_FDR.toPrecision(4)))+'</title></circle>');
        y+=h;
      }
      if(!items.length){
        body+=text(left+width/2,y+25,'No terms meet the display criteria',compact?12:15,'middle',400);
        y+=40;
      }
      if(!compact)body+=text(44,(start+y)/2+6,groups[i],18,'middle',700);
      for(let j=1;j<(inset?6:5);j++)body+=line(xAt(j/5),start,xAt(j/5),y);
      body+='<rect x="'+left+'" y="'+start+'" width="'+width+'" height="'+(y-start)+'" fill="none" stroke="#596572"/>'+points.join('');
      y+=15;
    }
    y-=15;
    for(let j=0;j<=5;j++){
      const x=xAt(j/5);
      body+='<path d="M'+x+' '+y+'v6" stroke="#243344"/>'+text(x,y+24,Number((maxRatio*j/5).toFixed(2))+'%',compact?12:14,'middle',400);
    }
    body+=text(left+width/2,y+45,'Gene ratio',18,'middle',700);
    const mid=y/2;
    body+='<defs><linearGradient id="oraColor" '+(compact?'x1="0" y1="0" x2="1" y2="0"':'x1="0" y1="1" x2="0" y2="0"')+'>'+colors.map((c,i)=>'<stop offset="'+i/(colors.length-1)+'" stop-color="rgb('+c.join(',')+')"/>').join('')+'</linearGradient></defs>';
    if(compact){
      body+=text(192,18,'−log₁₀(P)',15,'middle',500)+'<rect x="64" y="27" width="256" height="13" fill="url(#oraColor)"/>';
      [lo,(lo+hi)/2,hi].forEach((v,i)=>body+=text(64+128*i,58,Number(v.toFixed(hi-lo<1?3:1)),14,'middle',400));
    }else{
    body+='<text x="1031" y="'+(mid-61)+'" font-size="17">−log<tspan font-size="12" dy="4">10</tspan><tspan dy="-4">(</tspan><tspan font-style="italic">P</tspan>)</text>';
    body+='<rect x="1032" y="'+(mid-46)+'" width="18" height="92" fill="url(#oraColor)"/>';
    const ticks=hi-lo>=12&&hi-lo<=19?[5,10,15,20,25,30].filter(v=>v>=lo&&v<=hi):[];
    for(const v of ticks.length>=3?ticks:[lo,(lo+hi)/2,hi])
      body+=text(1060,mid+51-92*(v-lo)/(hi-lo),Number(v.toFixed(hi-lo<1?3:1)),15,'start',400);
    }
    if(report.simulation)body+=text(6,y+48,'Simulated data',compact?12:16,'start',400);
    return '<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Functional enrichment by gene ratio" width="'+full+'" height="'+(y+58)+'" viewBox="0 0 '+full+' '+(y+58)+'" font-family="Arial, sans-serif" fill="#13202e"><rect width="100%" height="100%" fill="white"/>'+body+'</svg>';
  }
  return {svg,top};
})();
if(typeof module!=='undefined')module.exports=enrichmentChart;
