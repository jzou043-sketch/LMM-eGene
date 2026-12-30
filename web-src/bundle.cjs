const fs=require('node:fs'),path=require('node:path');
const site=fs.existsSync('site/LMM_eGene.R')?'site':'..';
require('esbuild').buildSync({entryPoints:['worker.cjs'],outfile:path.join(site,'worker.js'),
  bundle:true,platform:'browser',minify:true,legalComments:'inline'});
