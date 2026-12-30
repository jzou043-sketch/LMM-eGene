// Build the browser kernel from the published R file, not a second statistical implementation.
const fs=require('node:fs'), os=require('node:os'), path=require('node:path');
const {execFileSync}=require('node:child_process');
const site=fs.existsSync('site/LMM_eGene.R')?'site':'..';
const output=path.join(site,'scan.wasm');
const src=fs.readFileSync(path.join(site,'LMM_eGene.R'),'utf8').replaceAll('\r','');
function part(a,b){
  const i=src.indexOf(a), j=src.indexOf(b,i+1);
  if(i<0||j<=i)throw Error('Check R source markers: '+a+' .. '+b);
  return src.slice(i,j);
}
// A scan runs inside a single dedicated worker. No OpenMP or mutex support needed.
const shared=part('#define EIGEN_DONT_PARALLELIZE','// [[Rcpp::export]]')
  .replace('#include <Rcpp.h>','').replace('using namespace Rcpp;','')
  .replaceAll('std::mutex lock;','').replace(/std::lock_guard<std::mutex> guard\([^)]+\);/g,'');
const loop=part('    Profile model(input,j,spectrum);','  return List::create(_["fit"]');
const acat=part('  const long double pi=', '  return List::create(_["p"]');
const source=shared+fs.readFileSync('bridge.cpp','utf8')
  .replace('/* RCPP_SCAN */',()=>loop).replace('/* RCPP_ACAT */',()=>acat);
const temp=fs.mkdtempSync(path.join(os.tmpdir(),'lmm-wasm-'));
const unit=path.join(temp,'kernel.cpp');
const {WASI_SDK_PATH,EIGEN_INCLUDE}=process.env;
if(!WASI_SDK_PATH||!EIGEN_INCLUDE) throw Error('Set WASI_SDK_PATH and EIGEN_INCLUDE');
try {
  fs.writeFileSync(unit,source);
  execFileSync(path.join(WASI_SDK_PATH,'bin',process.platform==='win32'?'clang++.exe':'clang++'),
    ['-std=c++17','-O3','-DNDEBUG','-fno-exceptions','-fno-rtti','-DEIGEN_NO_DEBUG','-DEIGEN_MPL2_ONLY',
     '-I'+EIGEN_INCLUDE,'-mexec-model=reactor','-Wl,--strip-all','-Wl,-z,stack-size=2097152',
     ...['malloc','free','compute','combine'].map(sym=>'-Wl,--export='+sym),unit,'-o',output],
    {stdio:'inherit',windowsHide:true});
  const mod=new WebAssembly.Module(fs.readFileSync(output));
  console.log(WebAssembly.Module.imports(mod));
} finally {fs.unlinkSync(unit);fs.rmdirSync(temp)}
