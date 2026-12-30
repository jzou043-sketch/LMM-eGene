'use strict';
module.exports=function readOrgDB(SQL,bytes,spec,labels){
  const db=new SQL.Database(bytes);
  try{
    db.run('PRAGMA trusted_schema=OFF; PRAGMA query_only=ON;');
    const taxon=db.exec("SELECT value FROM metadata WHERE name='Taxonomy ID'")[0]?.values[0][0];
    if(+taxon!==spec.taxon)throw Error('Wrong OrgDb. Expected '+spec.latin+' (taxon '+spec.taxon+').');
    const tables=new Set(db.exec("SELECT name FROM sqlite_master WHERE type='table'")[0].values.flat());
    const genes=new Map(),groups=new Map();
    function each(query,fn){
      const stmt=db.prepare(query);
      try{while(stmt.step())fn(...stmt.get())}finally{stmt.free()}
    }
    for(const [table,key] of [['entrez_genes','ENTREZID'],['genes','GID'],['gene_info','SYMBOL'],['ensembl','ENSEMBL'],['alias','ALIAS'],['refseq','REFSEQ']]){
      if(!tables.has(table))continue;
      each('SELECT _id,'+key+' FROM '+table,(id,v)=>{
        if(!v||/\s/.test(v))return;
        if(!genes.has(id))genes.set(id,new Set());
        genes.get(id).add(String(v));
      });
    }
    each('SELECT _id,GOALL FROM go_all',(id,term)=>{
      if(!labels[term]||!genes.has(id))return;
      if(!groups.has(term))groups.set(term,new Set());
      groups.get(term).add(genes.get(id).values().next().value);
    });
    if(!groups.size)throw Error('No usable GO memberships in this OrgDb. Use custom annotations.');
    return Array.from(genes.values(),v=>[...v].join('\t')).join('\n')+'\n\n'+
      Array.from(groups,([term,set])=>['GO '+labels[term][0],term,labels[term][1],...set].join('\t')).join('\n');
  }finally{db.close()}
};
