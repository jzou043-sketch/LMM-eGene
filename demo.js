function example(model){
  let seed=413;
  const rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
  const noise=()=>Math.sqrt(-2*Math.log(rand()))*Math.cos(6.2831853*rand());
  const seq=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
  const id=(prefix,i)=>prefix+String(i+1).padStart(3,'0');
  const num=x=>+x.toFixed(5);
  const ri=model==='subject_ri', kin=model==='kinship', n=96;
  const samples=seq(ri?n*4:n,i=>id(ri?'C':'S',i));
  const units=seq(n,i=>id(ri?'D':'S',i));
  // Human symbols and chromosomes from a curated GEUVADIS panel. Only
  // the identifiers are real; genotypes, SNP positions and expression are simulated.
  const panel=`
    MRPL19:2 RPSAP19:1 RPL22L1:3 SRSF10:1 RPS14:5 CYP2J2:1 RPS10:6 PSRC1:1 RPL8:8 INTS3:1
    MRPL48:11 USP25:21 MRPL52:14 ASH1L:1 MRPS7:17 FAHD2A:2 RPS11:19 CALCRL:2 MRPS26:20 KANSL1L:2
    ATP5PB:1 MRPS5:2 NDUFS1:2 RUBCN:3 NDUFC1:4 GOLIM4:3 ATP6V0E1:5 CELSR3:3 NDUFB9:8 USP46:4
    ATP5F1C:10 LAMTOR3:4 ATP5MC2:12 TRIM60P14:4 ATP6V0D1:16 SUB1:5 COX11:17 TSPAN17:5 UQCR11:19 ATF6B:6
    AK4:1 MTFR2:6 ADCY3:2 TRIM27:6 GMPS:3 YKT6:7 NUDT9:4 SND1:7 ENPP4:6 BZW2:7
    ENTPD2:9 CHRNA6:8 AMPD3:11 MINCR:8 PDE8A:15 RPL23AP57:9 NME1-NME2:17 RPS6P10:9 ADA:20 ZNF25:10
    CTSS:1 SUV39H2:10 MANBA:4 MSRB2:10 DTNBP1:6 DNAJC4:11 LAPTM4B:8 ABTB2:11 AP3M1:10 ARCN1:11
    TPCN2:11 UNG:12 BORCS5:12 CDKN1B:12 CLCN7:16 TRAFD1:12 GAA:17 ABCB9:12 CTSZ:20 TNFRSF19:13
    PSMD4:1 LTB4R:14 PSMB9:6 IGHG4:14 PSMB8:6 MAPKBP1:15 PSMB7:9 HEXA:15 PSME1:14 OIP5:15
    PSMB5:14 NUDT21:16 PSMA4:15 TIGD7:16 PSMB6:17 IST1:16 PSMC5:17 CNP:17 PSMF1:20 DUS1L:17
    DARS2:1 RPL23AP75:17 PARS2:1 LIPG:18 FARSB:2 TIMM13:19 RARS1:5 ZNF765:19 LARS1:5 DPP9:19
    QRSL1:6 DACT3:19 FARS2:6 NCOA3:20 NARS2:11 SLCO4A1:20 CARS2:13 PRR5:22 SARS2:19 OSBP2:22
  `.trim().split(/\s+/).map(x=>x.split(':'));
  const genes=panel.map(([name])=>name);
  const chromosomes=panel.map(([,chr])=>Number(chr));
  const snps=seq(480,i=>id('simSNP',i));
  const dosage=seq(n,()=>snps.map(()=>+(rand()<.39)+ +(rand()<.39)));
  const factors=seq(n,()=>seq(4,()=>num(noise()/2)));
  const u=seq(n,()=>genes.map(noise)), family=seq(n/4,()=>genes.map(noise));
  const weights=seq(4,()=>genes.map(noise));
  const age=seq(n,()=>num(noise()));
  const subject=i=>ri?Math.floor(i/4):i;
  const expression=samples.map((s,i)=>{
    const j=subject(i);
    return [s,...genes.map((_,k)=>{
      const random=ri?u[j][k]:kin?(u[j][k]+family[Math.floor(j/4)][k])/Math.sqrt(2):
        factors[j].reduce((sum,v,a)=>sum+v*weights[a][k],0);
      const signal=k%2===0?(dosage[j][4*k]-.78)*2.1:0;
      const batch=(j<n/2?1:-1)*(k%4<2?1:-1)*.85;
      return num(6+signal+random*.72+.27*age[j]+batch+noise()*.68);
    })];
  });
  return {
    expression:[['sample_id',...genes],...expression],
    genotypes:[[ri?'subject_id':'sample_id',...snps],...units.map((s,i)=>[s,...dosage[i]])],
    cis:[['gene_id','snp_id','chromosome','position'],...snps.map((s,i)=>{
      const k=Math.floor(i/4),chr=chromosomes[k];
      return [genes[k],s,chr,1000000+chromosomes.slice(0,k).filter(c=>c===chr).length*550000+(i%4)*31571];
    })],
    structure:[['sample_id',...ri?['subject_id']:kin?samples:['U1','U2','U3','U4']],
      ...samples.map((s,i)=>[s,...ri?[units[subject(i)]]:kin?seq(n,j=>j===i?1:Math.floor(i/4)===Math.floor(j/4)?.5:0):factors[i]])],
    covariates:[['sample_id','age_z','batch'],...samples.map((s,i)=>[s,age[subject(i)],+(subject(i)>=n/2)])]
  };
}
if(typeof module!=='undefined') module.exports=example;
