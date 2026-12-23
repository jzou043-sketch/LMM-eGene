"""Convert real eQTL data to double-precision, column-major inputs for the user's R LMM.
No simulated expression or truth labels are created. Run --help for scopes and filters.
"""
import argparse, gzip, hashlib, io, json, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, linalg

ROOT = Path(__file__).resolve().parents[1]

def say(*s):
    print(*s, flush=True)

def unzip_selected(path, predicate, output):
    output.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path) as z:
        for item in z.infolist():
            if item.is_dir() or not predicate(item.filename):
                continue
            target = (output / item.filename).resolve()
            if not target.is_relative_to(output.resolve()):
                raise ValueError('Unsafe archive path')
            if not target.exists() or target.stat().st_size != item.file_size:
                z.extract(item, output)

def write_matrix(path, value):
    value = np.asarray(value)
    with Path(path).open('wb') as f:
        for first in range(0, value.shape[1], 64):
            np.asarray(value[:, first:first+64], dtype='<f8').ravel(order='F').tofile(f)

def design(frame, numeric=(), categorical=()):
    columns = {'Intercept': np.ones(len(frame))}
    for col in numeric:
        v = pd.to_numeric(frame[col], errors='raise').to_numpy(float)
        if not np.isfinite(v).all():
            raise ValueError('Nonfinite covariate: '+col)
        if np.std(v) > 1e-10:
            columns[col] = (v-v.mean())/v.std()
    for col in categorical:
        d = pd.get_dummies(frame[col].astype(str), prefix=col, drop_first=True, dtype=float)
        columns.update({k: d[k].to_numpy() for k in d})
    allnames=list(columns);allvalues=np.column_stack(list(columns.values()))
    gram=allvalues.T@allvalues;selected=[]
    for k in range(len(allnames)):
        residual=gram[k,k]
        if selected:
            cross=gram[np.ix_(selected,[k])].ravel()
            residual-=cross@np.linalg.solve(gram[np.ix_(selected,selected)],cross)
        if residual>1e-9*max(gram[k,k],1):selected.append(k)
    return allvalues[:,selected], [re.sub(r'[^A-Za-z0-9_]', '_', allnames[k]) for k in selected]

def normalize_counts(counts):
    lib = np.asarray(counts.sum(axis=1)).ravel()
    if np.any(lib <= 0):
        raise ValueError('Zero library size')
    cpm = counts * (1e6/lib[:, None])
    good = ((cpm >= 1).mean(axis=0) >= .2) & (np.var(np.log1p(cpm), axis=0)>1e-8)
    return np.log1p(cpm), good

def qc_genotypes(G, markers, maf=.05, call_rate=.98):
    finite = np.isfinite(G)
    call = finite.mean(axis=0)
    mean = np.divide(np.nansum(G, axis=0), finite.sum(axis=0),
                     out=np.full(G.shape[1], np.nan), where=finite.sum(axis=0)>0)
    freq = mean/2
    keep = (call >= call_rate) & (np.minimum(freq,1-freq)>=maf)
    G = np.array(G[:, keep], dtype=float, copy=True)
    markers = markers.loc[keep].reset_index(drop=True).copy()
    means = mean[keep]
    missing = ~np.isfinite(G)
    if missing.any():
        rr, cc = np.where(missing); G[rr, cc] = means[cc]
    variable = np.var(G,axis=0)>1e-8
    markers['maf'] = np.minimum(freq[keep],1-freq[keep])
    markers['call_rate'] = call[keep]
    markers['imputation_mean'] = means
    return G[:,variable], markers.loc[variable].reset_index(drop=True)

def finalize(out, scenario, genes, markers, G, X, xnames, samples, Y=None,
             Y_path=None, K=None, U=None, subject=None, donors=None, notes=None):
    """Prune to SNPs in real cis windows; keep exact alignment and double dosages."""
    out.mkdir(parents=True,exist_ok=True)
    if (out/'CONVERSION_COMPLETE').exists():
        raise RuntimeError('Already converted: '+str(out))
    cis, good = [], []
    for j, g in genes.iterrows():
        ids = np.flatnonzero((markers.chr.astype(str).to_numpy()==str(g.chr)) &
              (np.abs(markers.pos.to_numpy()-int(g.center))<=1_000_000))
        if len(ids):
            good.append(j); cis.append(ids)
    if not good:
        raise ValueError('No genes with cis SNPs')
    used = np.unique(np.concatenate(cis))
    lookup = np.full(len(markers),-1,dtype=int);lookup[used]=np.arange(len(used))
    cis = [lookup[i].tolist() for i in cis]
    genes = genes.loc[good].reset_index(drop=True)
    markers = markers.iloc[used].reset_index(drop=True)
    if Y is not None:
        Y = Y[:,good]
        write_matrix(out/'Y.bin',Y)
    else:
        # Sparse single-cell export writes all candidate columns first.
        old_n = Path(Y_path).stat().st_size//(8*len(samples))
        source = np.memmap(Y_path,dtype='<f8',mode='r',shape=(len(samples),old_n),order='F')
        with (out/'Y.bin').open('wb') as f:
            for j in good:
                np.asarray(source[:,j],dtype='<f8').tofile(f)
        del source
    with (out/'G.bin').open('wb') as f:
        for first in range(0,len(used),64):
            block=np.asarray(G[:,used[first:first+64]],dtype='<f8')
            if not np.isfinite(block).all():raise ValueError('Nonfinite G')
            block.ravel(order='F').tofile(f)
    mats = {'X':X,'K':K,'U':U}
    dims={'Y':[len(samples),len(genes)],'G':[G.shape[0],len(used)]}
    for name,m in mats.items():
        if m is not None:
            if not np.isfinite(m).all():raise ValueError('Nonfinite '+name)
            write_matrix(out/(name+'.bin'),m);dims[name]=list(m.shape)
    genes.to_csv(out/'genes.tsv',sep='\t',index=False)
    markers.to_csv(out/'markers.tsv',sep='\t',index=False)
    samples.to_csv(out/'samples.tsv',sep='\t',index=False)
    if donors is not None:donors.to_csv(out/'donors.tsv',sep='\t',index=False)
    meta=dict(schema='lmm-real-v1',scenario=scenario,dims=dims,x_names=xnames,
              cis=cis,dtype='float64',endian='little',order='F',truth_available=False,
              cis_window_bp=1_000_000,notes=notes or {})
    if subject is not None:
        meta['subject'] = np.asarray(subject,dtype=int).tolist()
        meta['counts'] = np.bincount(subject,minlength=len(donors)).tolist()
    (out/'manifest.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    (out/'CONVERSION_COMPLETE').write_text('Real expression and double genotypes exported; no ground truth.\n')
    say('READY',out.name,dims,'tests',sum(map(len,cis)))
    return out

def ail(chrs,args):
    base=ROOT/'LGxSM_AIL'/'extracted'
    expr=pd.read_csv(base/'hipNormCounts.expr.txt',sep='\t',index_col=0)
    expr.index=expr.index.astype(str)
    ph=pd.read_csv(base/'ail.phenos.final.txt',sep='\t',dtype={'id':str})
    if ph.id.duplicated().any():raise ValueError('Duplicate AIL IDs')
    ids=expr.index.tolist();positions=ph.set_index('id').index.get_indexer(ids)
    if np.any(positions<0):raise ValueError('AIL expression IDs absent from genotype order')
    cov=ph.set_index('id').loc[ids].reset_index()
    ann=pd.read_csv(base/'eqtl/gene_lists/matchGenesAll.txt',sep='\t')
    ann=ann.rename(columns={'Associated Gene Name':'gene_id','Chromosome Name':'chr','Gene Start (bp)':'start','Gene End (bp)':'end','Strand':'strand','Ensembl Gene ID':'ensembl'})
    ann['chr']=ann.chr.astype(str);ann['center']=np.where(ann.strand==1,ann.start,ann.end)
    ann=ann[~ann.gene_id.duplicated(keep=False) & ann.gene_id.isin(expr.columns)].copy()
    values=np.log1p(expr.to_numpy(float))
    variance=values.var(axis=0)
    ann=ann[ann.gene_id.isin(expr.columns[variance>1e-8])]
    # GRM accumulates a deterministic 1-in-20 subset of QC variants across all autosomes.
    n=len(ids); ksum={str(c):np.zeros((n,n)) for c in range(1,20)}
    kcount={str(c):0 for c in range(1,20)}; saved={c:[] for c in chrs}
    outbase=ROOT/'lmm_ready'; temporary=outbase/'_ail_genotypes';temporary.mkdir(exist_ok=True)
    handles={c:(temporary/('chr'+c+'.bin')).open('wb') for c in chrs}
    use=[0,1,2,3]+(positions+4).tolist();seen=0
    reader=pd.read_csv(base/'ail.genos.dosage.gwasSNPs.txt.gz',sep='\t',header=None,usecols=use,chunksize=3000)
    for b in reader:
        # pandas usecols preserves file order; reorder to expression sample order explicitly.
        data=b.loc[:,(positions+4).tolist()].to_numpy(float).T
        m=pd.DataFrame(dict(chr=b[0].astype(str).str.replace('chr','',regex=False),pos=b[1],ref=b[2],alt=b[3]))
        m['snp_id']=m.chr+':'+m.pos.astype(str)+':'+m.ref+':'+m.alt
        G,m=qc_genotypes(data,m,args.maf)
        for c in m.chr.unique():
            if c not in ksum:continue
            loc=np.flatnonzero(m.chr.to_numpy()==c)
            bg=loc[(seen+loc)%20==0]
            if len(bg):
                z=G[:,bg];p=z.mean(axis=0)/2;z=(z-2*p)/np.sqrt(2*p*(1-p))
                ksum[c]+=z@z.T;kcount[c]+=len(bg)
            if c in handles:
                np.asarray(G[:,loc],dtype='<f8').ravel(order='F').tofile(handles[c]);saved[c].append(m.iloc[loc])
        seen+=len(m)
        if seen and seen%50000<3000:say('AIL QC variants',seen)
    for f in handles.values():f.close()
    total=sum(ksum.values());total_count=sum(kcount.values())
    if total_count<n:raise ValueError('Insufficient background markers')
    w,v=np.linalg.eigh(total/total_count);pcs=v[:,-3:][:,::-1]
    for j in range(3):cov['genetic_PC'+str(j+1)]=pcs[:,j]
    X,xnames=design(cov,numeric=['gen','genetic_PC1','genetic_PC2','genetic_PC3'],categorical=['sex','batch'])
    for c in chrs:
        markers=pd.concat(saved[c],ignore_index=True)
        G=np.memmap(temporary/('chr'+c+'.bin'),dtype='<f8',mode='r',shape=(n,len(markers)),order='F')
        genes=ann[ann.chr==c].copy().reset_index(drop=True)
        indices=expr.columns.get_indexer(genes.gene_id)
        K=(total-ksum[c])/(total_count-kcount[c]);K/=np.trace(K)/n
        K=(K+K.T)/2
        eig=np.linalg.eigvalsh(K)
        if eig.min() < -1e-8:raise ValueError('GRM not PSD')
        finalize(outbase/('AIL_HIP_chr'+c),'kinship',genes,markers,G,X,xnames,
                 pd.DataFrame({'sample_id':ids}),Y=values[:,indices],K=K,
                 notes=dict(source='LGxSM AIL HIP',genome='mm10',expression='log1p(source normalized counts); source values range 0 to >50000',
                 covariance='LOCO GRM, standardized genotype, every 20th QC variant; mean diagonal 1',
                 background_markers=total_count-kcount[c],effect_allele='ALT',maf=args.maf))
        del G

def geuv_expression():
    base=ROOT/'GEUVADIS'
    frame=pd.read_csv(base/'GD660.GeneQuantCount.txt.gz',sep='\t')
    sdrf=pd.read_csv(base/'E-GEUV-1.sdrf.txt',sep='\t')
    sdrf=sdrf.drop_duplicates('Assay Name').set_index('Assay Name')
    assays=frame.columns[4:]
    # This SDRF describes the 462 primary assays; GD660 additionally has 198 replicates.
    # Assay IDs encode the individual before the first dot. Cross-check every primary assay.
    individuals=np.array([a.split('.')[0] for a in assays])
    if not all(re.fullmatch(r'(HG|NA)\d+',i) for i in individuals):raise ValueError('Unexpected assay ID format')
    primary=assays.isin(sdrf.index)
    if not np.array_equal(individuals[primary],sdrf.loc[assays[primary],'Characteristics[individual]'].astype(str).to_numpy()):
        raise ValueError('Assay-prefix IDs disagree with SDRF')
    if not set(individuals).issubset(set(sdrf['Characteristics[individual]'].astype(str))):
        raise ValueError('Replicate donor absent from SDRF')
    # Retain the unique, QC-passed GD462 donors; collapse technical replicates by sum.
    with gzip.open(base/'GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz','rt') as f:
        wanted=f.readline().rstrip().split('\t')[4:]
    order=[i for i in wanted if i in set(individuals)]
    if len(order)!=462:raise ValueError('Expected 462 unique GD462 donors')
    counts=frame.iloc[:,4:].to_numpy(float)
    combined=np.column_stack([counts[:,individuals==i].sum(axis=1) for i in order]).T
    Y,good=normalize_counts(combined)
    genes=frame.iloc[:,0:4].copy();genes.columns=['gene_id','symbol','chr','center']
    genes['chr']=genes.chr.astype(str).str.replace('chr','',regex=False)
    cov=pd.DataFrame({'sample_id':order})
    individual_meta=sdrf.reset_index().drop_duplicates('Characteristics[individual]').set_index('Characteristics[individual]')
    for dst,src in [('sex','Characteristics[sex]'),('ancestry','Characteristics[ancestry category]')]:
        cov[dst]=individual_meta.loc[order,src].to_numpy()
    cov['technical_replicates']=[int(sum(individuals==i)) for i in order]
    return Y[:,good],genes.loc[good].reset_index(drop=True),cov

def vcf_to_matrix(path,ids,tmp,maf):
    header=None;markers=[];calls=np.zeros(len(ids),dtype=int);count=0
    with gzip.open(path,'rt') as f, tmp.open('wb') as out:
        for line in f:
            if line.startswith('##'):continue
            a=line.rstrip().split('\t')
            if line.startswith('#CHROM'):
                header=a[9:];ix=np.array([header.index(i)+9 for i in ids]);continue
            if len(a[3])!=1 or len(a[4])!=1 or a[6] not in ('PASS','.'):continue
            fmt=a[8].split(':');ds=fmt.index('DS') if 'DS' in fmt else None;gt=fmt.index('GT') if 'GT' in fmt else None
            g=np.full(len(ids),np.nan)
            for j,k in enumerate(ix):
                v=a[k].split(':')
                if ds is not None and ds<len(v) and v[ds] not in ('.',''):
                    g[j]=float(v[ds])
                elif gt is not None and gt<len(v) and '.' not in v[gt]:
                    g[j]=sum(map(int,re.split('[|/]',v[gt])))
            if np.any((g[np.isfinite(g)]<0)|(g[np.isfinite(g)]>2)):raise ValueError('Invalid VCF dosage')
            calls+=np.isfinite(g);count+=1;g.astype('<f8').tofile(out)
            markers.append((a[0],int(a[1]),a[2] if a[2]!='.' else ':'.join(a[:2]+a[3:5]),a[3],a[4]))
            if count%100000==0:say(path.name,'variants',count)
    if count==0:raise ValueError('Empty VCF')
    keep=calls/count>=.95
    say('VCF sample call-rate filter',int(keep.sum()),'/',len(ids))
    if keep.sum()<40:raise ValueError('Too few genotyped samples')
    raw=np.memmap(tmp,dtype='<f8',mode='r',shape=(len(ids),count),order='F')
    m=pd.DataFrame(markers,columns=['chr','pos','snp_id','ref','alt'])
    blocks=[];marker_blocks=[]
    for start in range(0,count,4096):
        Gchunk,Mchunk=qc_genotypes(np.asarray(raw[keep,start:start+4096]),m.iloc[start:start+4096].reset_index(drop=True),maf)
        if Gchunk.shape[1]:blocks.append(Gchunk);marker_blocks.append(Mchunk)
    G=np.concatenate(blocks,axis=1);m=pd.concat(marker_blocks,ignore_index=True)
    del raw
    return G,m,keep

def geuv(chrs,args):
    Y,genes,cov=geuv_expression()
    for c in chrs:
        paths=list((ROOT/'GEUVADIS').glob('GEUVADIS.chr'+c+'.*.vcf.gz'))
        if not paths:raise FileNotFoundError('Chromosome '+c+' not downloaded')
        tmp=ROOT/'lmm_ready'/('_geuv_chr'+c+'.tmp.bin')
        G,markers,keep=vcf_to_matrix(paths[0],cov.sample_id.tolist(),tmp,args.maf)
        co=cov.loc[keep].reset_index(drop=True);YY=Y[keep,:]
        X,xnames=design(co,numeric=['technical_replicates'],categorical=['sex','ancestry'])
        # Estimate U from OTHER chromosomes, after removing known fixed covariates.
        bg=YY[:,genes.chr.to_numpy()!=c]
        sd=bg.std(axis=0);bg=bg[:,sd>1e-8];bg=(bg-bg.mean(axis=0))/bg.std(axis=0)
        q,_=np.linalg.qr(X);bg-=q@(q.T@bg)
        eig,V=np.linalg.eigh(bg@bg.T/bg.shape[1]);rank=min(args.rank,len(co)-X.shape[1]-2)
        U=V[:,-rank:]*np.sqrt(np.maximum(eig[-rank:],0))
        U*=np.sqrt(len(co)/np.sum(U*U))
        target=np.flatnonzero(genes.chr.to_numpy()==c)
        finalize(ROOT/'lmm_ready'/('GEUVADIS_chr'+c),'lowrank',genes.iloc[target].reset_index(drop=True),markers,G,X,xnames,co,
                 Y=YY[:,target],U=U,notes=dict(source='GEUVADIS',genome='GRCh37',
                 expression='technical replicates summed, log1p(CPM), CPM>=1 in >=20% donors',
                 covariance='PCA of expression from other chromosomes after X projection; weighted U scaled trace(UUt)/n=1',
                 rank=rank,background_genes=bg.shape[1],effect_allele='ALT dosage DS, fallback GT',maf=args.maf,
                 sample_call_rate_threshold=.95))
        del G
        tmp.unlink()

def decode(a):
    return np.array([x.decode() if isinstance(x,bytes) else str(x) for x in a])

def h5frame(group):
    import h5py
    index=group.attrs.get('_index','_index')
    if isinstance(index,bytes):index=index.decode()
    frame=pd.DataFrame(index=decode(group[index][:]))
    for k,item in group.items():
        if k==index:continue
        if isinstance(item,h5py.Group) and 'codes' in item:
            cat=decode(item['categories'][:]);codes=item['codes'][:]
            frame[k]=np.array([cat[i] if i>=0 else '' for i in codes])
        elif isinstance(item,h5py.Dataset) and item.ndim==1:
            v=item[:];frame[k]=decode(v) if v.dtype.kind in ('S','O','U') else v
    return frame

def onek_gene_centers():
    rows=[]
    with zipfile.ZipFile(ROOT/'OneK1K/OneK1K_TensorQTL_top_eQTL_summary.zip') as z:
        for n in z.namelist():
            if n.startswith('__MACOSX') or not n.endswith('.csv'):continue
            d=pd.read_csv(z.open(n),sep='\t',usecols=['phenotype_id','variant_id','tss_distance'])
            c=d.variant_id.str.split(':',expand=True)
            for gene,chrom,pos,dist in zip(d.phenotype_id,c[0],c[1],d.tss_distance):
                rows.append((gene,str(chrom),int(pos)-int(dist)))
    d=pd.DataFrame(rows,columns=['gene_id','chr','center']).drop_duplicates()
    bad=d.gene_id.duplicated(keep=False)
    if bad.any():
        say('Excluding ambiguous author coordinates',d.loc[bad,'gene_id'].nunique());d=d[~bad]
    return d.reset_index(drop=True)

def read_plink(base,chrom,donor_ids,maf):
    fam=pd.read_csv(str(base)+'.fam',sep=r'\s+',header=None,dtype=str)
    if fam[1].duplicated().any():raise ValueError('Duplicate FAM IDs')
    idx=fam[1].tolist();order=np.array([idx.index(i) for i in donor_ids])
    selections=[];markerparts=[];total=0
    for bim in pd.read_csv(str(base)+'.bim',sep=r'\s+',header=None,dtype={0:str,1:str,4:str,5:str},chunksize=100000):
        local=np.flatnonzero(bim[0].to_numpy()==chrom)
        selections.append(total+local);markerparts.append(bim.iloc[local]);total+=len(bim)
    select=np.concatenate(selections)
    markers=pd.concat(markerparts,ignore_index=True);markers.columns=['chr','snp_id','cm','pos','a1','a2']
    n=len(fam);stride=(n+3)//4
    with open(str(base)+'.bed','rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01':raise ValueError('Expected SNP-major PLINK BED')
    bed=np.memmap(str(base)+'.bed',dtype='u1',mode='r',offset=3,shape=(total,stride))
    cached=base.parent/('decoded_chr'+chrom+'.bin');parts=[];q=0
    table=np.array([2,np.nan,1,0]) # BED 00=A1/A1, 10=A1/A2, 11=A2/A2
    with cached.open('wb') as out:
        for start in range(0,len(select),2048):
            block=np.asarray(bed[select[start:start+2048]])
            code=(block[:,order//4]>>(2*(order%4)[None,:]))&3
            g,m=qc_genotypes(table[code].T,markers.iloc[start:start+2048].reset_index(drop=True),maf)
            g.astype('<f8').ravel(order='F').tofile(out);parts.append(m);q+=g.shape[1]
    del bed
    return np.memmap(cached,dtype='<f8',mode='r',shape=(len(donor_ids),q),order='F'),pd.concat(parts,ignore_index=True)

def onek(chrs,args):
    import h5py
    base=ROOT/'OneK1K';plink=base/'plink';covdir=base/'covariates'
    unzip_selected(base/'plink_genotype_merged_980_donors.zip',lambda n:not n.startswith('__MACOSX') and n.endswith(('.bed','.bim','.fam')),plink)
    unzip_selected(base/'updated_covariates_OneK1K_980_donors.zip',lambda n:not n.startswith('__MACOSX') and n.endswith('.txt'),covdir)
    centers=onek_gene_centers()
    with h5py.File(base/'OneK1K_updated_14_celltypes_980_donors.h5ad','r') as h:
        obs=h5frame(h['obs']);var=h5frame(h['var'])
        say('OneK1K obs columns',obs.columns.tolist(),'var columns',var.columns.tolist())
        ctcol=next((k for k in ['new_names','cell_label','cell_type','celltype'] if k in obs),None)
        donorcol=next((k for k in ['individual','donor_id','sampleid','donor'] if k in obs),None)
        if ctcol is None or donorcol is None:raise ValueError('Unrecognized OneK1K metadata')
        types=obs[ctcol].astype(str).str.replace(' ','',regex=False).str.replace('_','',regex=False)
        aliases={'CD4_NC':'CD4+KLRB1-Tcell','CD4_ET':'CD4+KLRB1+Tcell'}
        mask=(types==args.cell_type.replace('_',''))|(types==aliases.get(args.cell_type,args.cell_type))
        co=pd.read_csv(covdir/'updated_OneK1K_980_donors_PFs'/(args.cell_type+'_mx_pf50.txt'),sep=r'\s+',dtype={'sampleid':str})
        fam=pd.read_csv(plink/'plink_merged_980_donors.fam',sep=r'\s+',header=None,dtype=str)
        good=co.dropna(subset=['age','sex','pc1','pc2','pc3','pc4','pc5','pc6'])
        ids=sorted(set(good.sampleid)&set(fam[1])&set(obs.loc[mask,donorcol].astype(str)))
        nums=obs.loc[mask,donorcol].astype(str).value_counts()
        ids=[i for i in ids if nums[i]>=args.min_cells]
        di={d:i for i,d in enumerate(ids)}
        donor_values=obs[donorcol].astype(str).to_numpy()
        rows=np.flatnonzero(mask & obs[donorcol].astype(str).isin(ids))
        subject=np.array([di[x] for x in donor_values[rows]])
        sorting=np.argsort(subject,kind='stable');rows=rows[sorting];subject=subject[sorting]
        if len(ids)<40:raise ValueError('Too few OneK1K donors')
        donors=co.set_index('sampleid').loc[ids].reset_index()
        geneids=var.index.str.strip().to_numpy()
        if not set(centers.gene_id)&set(geneids):
            col=next((k for k in ['GeneSymbol','features','gene_symbols','gene_name','feature_name','gene'] if k in var and set(centers.gene_id)&set(var[k].astype(str).str.strip())),None)
            if col is None:raise ValueError('Cannot match gene symbols')
            geneids=var[col].astype(str).str.strip().to_numpy()
        unique_symbols=~pd.Index(geneids).duplicated(keep=False)
        centers=centers[centers.gene_id.isin(geneids[unique_symbols])]
        gene_lookup={gene:i for i,gene in enumerate(geneids) if unique_symbols[i]}
        raw=h['X'];enc=raw.attrs.get('encoding-type','')
        if isinstance(enc,bytes):enc=enc.decode()
        if enc!='csr_matrix':raise ValueError('Expected CSR raw counts; actual '+str(enc))
        indptr=raw['indptr'][:]
        lib=np.zeros(len(obs));detected=np.zeros(len(obs))
        # Compute technical covariates from the complete library, not target chromosome genes.
        for start in range(0,len(obs),10000):
            stop=min(start+10000,len(obs));a,b=int(indptr[start]),int(indptr[stop])
            block=sparse.csr_matrix((raw['data'][a:b],raw['indices'][a:b],indptr[start:stop+1]-a),shape=(stop-start,len(var)))
            lib[start:stop]=np.asarray(block.sum(axis=1)).ravel();detected[start:stop]=np.diff(block.indptr)
        valid=lib[rows]>0;rows=rows[valid];subject=subject[valid]
        # Recheck minimum cells after removing zero libraries.
        counts=np.bincount(subject,minlength=len(ids));keepdonor=counts>=args.min_cells
        maskrows=keepdonor[subject];rows=rows[maskrows];subject=subject[maskrows]
        remap=np.full(len(ids),-1);remap[keepdonor]=np.arange(keepdonor.sum());subject=remap[subject]
        donors=donors.loc[keepdonor].reset_index(drop=True);ids=donors.sampleid.tolist()
        cellcov=donors[['age','sex','pc1','pc2','pc3','pc4','pc5','pc6']].iloc[subject].reset_index(drop=True)
        cellcov['log_library_size']=np.log1p(lib[rows]);cellcov['log_detected_genes']=np.log1p(detected[rows])
        # Include technical pool when supplied by the author, as a fixed covariate.
        batchcol=next((k for k in ['pool','latent','batch'] if k in obs),None)
        cat=['sex']
        if batchcol:cellcov['batch']=obs.iloc[rows][batchcol].astype(str).to_numpy();cat.append('batch')
        X,xnames=design(cellcov,numeric=['age','pc1','pc2','pc3','pc4','pc5','pc6','log_library_size','log_detected_genes'],categorical=cat)
        samples=pd.DataFrame({'sample_id':obs.index[rows]+'__row_'+rows.astype(str),
                             'original_barcode':obs.index[rows],'source_row_0based':rows,'donor_id':np.array(ids)[subject]})
        for c in chrs:
            genes=centers[(centers.chr==c)&centers.gene_id.isin(geneids)].reset_index(drop=True)
            colidx=np.array([gene_lookup[g] for g in genes.gene_id])
            yyfile=ROOT/'lmm_ready'/('_onek_chr'+c+'.tmp.bin')
            yy=np.memmap(yyfile,dtype='<f8',mode='w+',shape=(len(rows),len(genes)),order='F')
            nonzero=np.zeros(len(genes),dtype=int);ysum=np.zeros(len(genes));ysumsq=np.zeros(len(genes))
            # Access source rows in source order to minimize HDF5 seeks; map back to donor-sorted rows.
            rowlookup=np.full(len(obs),-1,dtype=int);rowlookup[rows]=np.arange(len(rows))
            for start in range(0,len(obs),5000):
                stop=min(start+5000,len(obs));sel=np.flatnonzero(rowlookup[start:stop]>=0)
                if not len(sel):continue
                a,b=int(indptr[start]),int(indptr[stop])
                block=sparse.csr_matrix((raw['data'][a:b],raw['indices'][a:b],indptr[start:stop+1]-a),shape=(stop-start,len(var)))
                targetrows=start+sel;values=block[sel,:][:,colidx].toarray().astype(float)
                nonzero+=(values>0).sum(axis=0)
                values=np.log1p(values*(10000/lib[targetrows,None]))
                ysum+=values.sum(axis=0);ysumsq+=(values*values).sum(axis=0)
                yy[rowlookup[targetrows],:]=values
            yy.flush()
            expressed=(nonzero/len(rows)>=.05)&(ysumsq/len(rows)-(ysum/len(rows))**2>1e-8)
            gkeep=genes.loc[expressed].reset_index(drop=True)
            filtered=ROOT/'lmm_ready'/('_onek_filtered_chr'+c+'.tmp.bin')
            with filtered.open('wb') as f:
                for j in np.flatnonzero(expressed):np.asarray(yy[:,j],dtype='<f8').tofile(f)
            del yy
            G,markers=read_plink(plink/'plink_merged_980_donors',c,ids,args.maf)
            finalize(ROOT/'lmm_ready'/('OneK1K_'+args.cell_type+'_chr'+c),'subject_ri',gkeep,markers,G,X,xnames,samples,
                 Y_path=filtered,subject=subject,donors=donors,notes=dict(source='OneK1K 980 donors',cell_type=args.cell_type,
                 expression='raw counts normalized to 10000/library and log1p; detected in >=5% cells',
                 min_cells_per_donor=args.min_cells,maf=args.maf,effect_allele='PLINK BIM A1',
                 cis_center='author gene center recovered as variant_position minus tss_distance; not strand-specific TSS',
                 coordinates='same coordinate system as author genotype and QTL files; no cross-build matching',
                 peer_factors='not included in cell-level X'))
            del G;yyfile.unlink();filtered.unlink()
            (plink/('decoded_chr'+c+'.bin')).unlink()

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=['ail','geuv','onek'],required=True)
    p.add_argument('--chromosomes',default='22',help='Comma-separated chromosomes. AIL: 1-19; human: 1-22.')
    p.add_argument('--maf',type=float,default=.05)
    p.add_argument('--rank',type=int,default=20)
    p.add_argument('--cell-type',default='CD4_NC')
    p.add_argument('--min-cells',type=int,default=20)
    args=p.parse_args();chrs=args.chromosomes.split(',')
    if not all(c.isdigit() and 1<=int(c)<= (19 if args.case=='ail' else 22) for c in chrs):
        p.error('Invalid chromosome selection')
    ROOT.joinpath('lmm_ready').mkdir(exist_ok=True)
    prefix={'ail':'AIL_HIP_chr','geuv':'GEUVADIS_chr','onek':'OneK1K_'+args.cell_type+'_chr'}[args.case]
    chrs=[c for c in chrs if not (ROOT/'lmm_ready'/(prefix+c)/'CONVERSION_COMPLETE').exists()]
    if not chrs:
        say('All requested chromosomes already converted; no files overwritten.')
        raise SystemExit(0)
    {'ail':ail,'geuv':geuv,'onek':onek}[args.case](chrs,args)
