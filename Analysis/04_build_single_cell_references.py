"""Build six-cell-type references from public raw UMI matrices and author annotations.

Run:
  python 04_build_single_cell_references.py --source inputs/single_cell
  python 04_build_single_cell_references.py --source inputs/single_cell --select-only
  python 04_build_single_cell_references.py --source inputs/single_cell --cancers PAAD --stellate

File names are listed in manifests/single_cell_source_files.csv and README.md.
All eligible cells are pooled. There is no downsampling or equal donor weighting.
The internal key CAF means Fibroblasts, not a separately validated malignant-state label.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, itertools, json, tarfile
import numpy as np
import pandas as pd
from scipy import io, sparse

HERE = Path(__file__).resolve().parent
AXES = ['malignant','CAF','myeloid','TNK','Bcell','endo']
ANNOTATIONS = {'COAD':'GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz',
               'HNSC':'GSE181919_Barcode_metadata.txt.gz',
               'LUAD':'GSE131907_Lung_Cancer_cell_annotation.txt.gz',
               'PAAD':'PAAD_author_all_celltype.txt','STAD':'Cells.csv'}
MATRICES = {'COAD':'GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz',
            'HNSC':'GSE181919_UMI_counts.txt.gz','LUAD':'GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz'}

def select_cells(co, source, stellate=False):
    path = source / ANNOTATIONS[co]
    manifest = pd.read_csv(HERE/'manifests/single_cell_source_files.csv')
    expected_hash = manifest.loc[manifest.filename.eq(path.name),'sha256'].iloc[0]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected_hash:
        raise ValueError(f'Annotation checksum differs from the frozen source: {path.name}')
    if co == 'COAD':
        d = pd.read_csv(path,sep='\t').rename(columns={'Index':'cell'})
        d = d[d.Class.eq('Tumor')].copy();d['donor'] = d.Patient
        d['axis'] = d.Cell_type.map({'Epithelial cells':'malignant','B cells':'Bcell','T cells':'TNK','Myeloids':'myeloid','Mast cells':'myeloid'})
        selected = d.Cell_type.eq('Stromal cells')
        d.loc[selected,'axis'] = d.loc[selected,'Cell_subtype'].map({'Myofibroblasts':'CAF','Stromal 1':'CAF','Stromal 2':'CAF','Stromal 3':'CAF','Lymphatic ECs':'endo','Stalk-like ECs':'endo','Tip-like ECs':'endo'})
        fields = ['Cell_type','Cell_subtype']
    elif co == 'HNSC':
        d = pd.read_csv(path,sep='\t',index_col=0);d.index.name='cell';d=d.reset_index()
        d = d[d['tissue.type'].eq('CA')].copy();d['donor']=d['patient.id']
        d['axis'] = d['cell.type'].map({'Malignant.cells':'malignant','Fibroblasts':'CAF','Macrophages':'myeloid','Dendritic.cells':'myeloid','Mast.cells':'myeloid','T.cells':'TNK','B_Plasma.cells':'Bcell','Endothelial.cells':'endo'})
        fields = ['cell.type']
    elif co == 'LUAD':
        d = pd.read_csv(path,sep='\t').rename(columns={'Index':'cell'})
        d = d[d.Sample_Origin.isin(['tLung','tL/B'])].copy();d['donor']=d.Sample
        d['axis'] = d['Cell_type.refined'].map({'Epithelial cells':'malignant','Fibroblasts':'CAF','Myeloid cells':'myeloid','MAST cells':'myeloid','T/NK cells':'TNK','B lymphocytes':'Bcell','Endothelial cells':'endo'})
        bad = d['Cell_type.refined'].eq('Fibroblasts') & ~d.Cell_subtype.isin(['COL13A1+ matrix FBs','COL14A1+ matrix FBs','Myofibroblasts','Undetermined'])
        d.loc[bad,'axis'] = np.nan
        fields = ['Cell_type','Cell_type.refined','Cell_subtype']
    elif co == 'PAAD':
        d = pd.read_csv(path,sep='\t').rename(columns={'cell.name':'cell'})
        d = d[d.cell.str.match(r'^T\d+_')].copy();d['donor']=d.cell.str.split('_').str[0]
        mapping = {'Ductal cell type 2':'malignant','Fibroblast cell':'CAF','Macrophage cell':'myeloid','T cell':'TNK','B cell':'Bcell','Endothelial cell':'endo'}
        if stellate: mapping['Stellate cell']='stellate'
        d['axis']=d.cluster.map(mapping);fields=['cluster']
    else:
        d = pd.read_csv(path).rename(columns={'cell_name':'cell'})
        d = d[d.source.eq('Primary_Tumor')].copy();d['donor']=d.patient
        d['axis']=d.cell_type.map({'Epithelial':'malignant','Fibroblast':'CAF','Macrophage':'myeloid','Dendritic':'myeloid','Mast':'myeloid','T_cell':'TNK','NK_cell':'TNK','B_cell':'Bcell','Endothelial':'endo'})
        d.loc[d.cell_type.eq('Fibroblast') & ~d.cell_cluster.isin(['STF1','STF3']),'axis']=np.nan
        fields=['cell_type','cell_cluster']
    missing = d[fields].isna().any(axis=1)
    missing |= d[fields].fillna('').astype(str).apply(lambda s:s.str.strip().eq('') | s.str.strip().str.lower().eq('not annotated')).any(axis=1)
    d.loc[missing,'axis']=np.nan
    d['included']=d.axis.notna()
    if not d.cell.is_unique: raise ValueError(f'Duplicate cell IDs: {co}')
    return d, fields

def stream_pool(co, cells, genes, source, axes):
    lookup={g:i for i,g in enumerate(genes)};pool=np.zeros((len(genes),len(axes)),dtype=np.int64)
    with gzip.open(source/MATRICES[co],'rt') as f:
        header=f.readline().rstrip('\r\n').split('\t');first=f.readline()
        values=first.rstrip('\r\n').split('\t',1)[1];n=len(np.fromstring(values,sep='\t',dtype=np.int64))
        names=header[1:] if len(header)==n+1 else header;names=[v.strip('"') for v in names]
        if co=='HNSC':names=[v.replace('.','-') for v in names]
        if len(names)!=n or len(set(names))!=n:raise ValueError('Invalid count-matrix header')
        index={v:i for i,v in enumerate(names)}
        if not set(cells.cell)<=set(index):raise ValueError('Selected cell missing from matrix')
        groups=[np.array([index[v] for v in cells.loc[cells.axis.eq(a),'cell']],dtype=int) for a in axes]
        seen=set()
        for line in itertools.chain([first],f):
            gene,values=line.rstrip('\r\n').split('\t',1);gene=gene.strip('"').strip().upper()
            if gene not in lookup or gene in seen:continue
            seen.add(gene);x=np.fromstring(values,sep='\t',dtype=np.int64)
            if len(x)!=n or (x<0).any():raise ValueError('Invalid UMI row')
            for k,take in enumerate(groups):pool[lookup[gene],k]=x[take].sum(dtype=np.int64)
        if len(seen)!=len(genes):raise ValueError('Reference gene universe is incomplete')
    return pd.DataFrame(pool,index=genes,columns=axes)

def pancreas_pool(cells, source, axes):
    labels=cells.set_index('cell');bars={};features={};blocks=[];donors=[];matched=set();gene_order=None
    with tarfile.open(source/'CRA001160_PDAC_verified_download.tar.gz',mode='r|gz',bufsize=4*1024*1024) as archive:
        for member in archive:
            if not member.isfile():continue
            parts=member.name.lstrip('./').split('/');sample,name=parts[0],parts[-1]
            if not sample.startswith('T'):continue
            if name=='barcodes.tsv':bars[sample]=[sample+'_'+v.split('-')[0] for v in archive.extractfile(member).read().decode().splitlines()]
            elif name=='genes.tsv':features[sample]=[v.split('\t')[-1].strip().upper() for v in archive.extractfile(member).read().decode().splitlines()]
            elif name=='matrix.mtx':
                if sample not in bars or sample not in features:raise ValueError('Archive must provide barcodes and genes before its matrix')
                X=io.mmread(archive.extractfile(member)).tocsc();names=bars[sample];symbols=features[sample]
                if X.shape!=(len(symbols),len(names)) or (X.data<0).any() or not np.equal(X.data,np.floor(X.data)).all():raise ValueError('Invalid pancreatic UMI matrix')
                unique=sorted(set(symbols))
                if gene_order is not None and unique!=gene_order:raise ValueError('Donor gene universes differ')
                gene_order=unique;codes=pd.Index(unique).get_indexer(symbols)
                merge=sparse.csr_matrix((np.ones(len(symbols),dtype=np.int64),(codes,np.arange(len(symbols)))),shape=(len(unique),len(symbols)))
                totals=np.zeros((len(symbols),len(axes)),dtype=np.int64)
                for k,a in enumerate(axes):
                    take=[i for i,c in enumerate(names) if c in labels.index and labels.at[c,'axis']==a]
                    totals[:,k]=np.asarray(X[:,take].sum(axis=1)).ravel();matched.update(names[i] for i in take)
                blocks.append(merge@totals);donors.append(sample);print('Pooled PAAD',sample,flush=True)
    if len(donors)!=24 or len(set(donors))!=24 or matched!=set(cells.cell):raise ValueError('Pancreatic donor/cell coverage mismatch')
    return pd.DataFrame(np.sum(blocks,axis=0),index=gene_order,columns=axes)

def gastric_pool(cells, source, axes):
    pools=[]
    for sample,md in cells.groupby('sample',sort=False):
        number=int(sample.removeprefix('sample'));path=source/f'GSM{5573465+number}_sample{number}.csv.gz'
        with gzip.open(path,'rt') as f:header=next(csv.reader(f))
        names=[sample+'_'+s.split('_')[0].split('-')[0].split('.')[0] for s in header[1:]]
        target=sample+'_'+md.cell.str.split('_').str[0].str.split('-').str[0]
        take=pd.Index(names).get_indexer(target)
        if (take<0).any() or len(set(names))!=len(names):raise ValueError('Gastric barcode mismatch')
        groups=[take[md.axis.eq(a)] for a in axes];parts=[];genes=[];complexity=np.zeros(len(names),dtype=np.int64)
        for chunk in pd.read_csv(path,index_col=0,chunksize=1000):
            x=chunk.to_numpy()
            if (x<0).any() or not np.equal(x,np.floor(x)).all():raise ValueError('Invalid gastric UMI values')
            complexity+=(x>0).sum(axis=0);genes.extend(chunk.index.str.strip().str.upper())
            parts.append(np.column_stack([x[:,ix].sum(axis=1,dtype=np.int64) for ix in groups]))
        if not np.array_equal(complexity[take],md.complexity.to_numpy()):raise ValueError('Gastric barcode-complexity check failed')
        pool=pd.DataFrame(np.vstack(parts),index=genes,columns=axes).groupby(level=0,sort=True).sum()
        if pools and not pool.index.equals(pools[0].index):raise ValueError('Gastric gene universes differ')
        pools.append(pool);print('Pooled STAD',sample,flush=True)
    return sum(pools[1:],start=pools[0])

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=HERE/'inputs/single_cell')
    parser.add_argument('--output',type=Path,default=HERE/'output/references')
    parser.add_argument('--cancers',nargs='+',choices=list(ANNOTATIONS),default=list(ANNOTATIONS))
    parser.add_argument('--select-only',action='store_true')
    parser.add_argument('--stellate',action='store_true')
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    if args.stellate and args.cancers!=['PAAD']:parser.error('--stellate requires --cancers PAAD')
    expected=pd.read_csv(HERE/'manifests/expected_reference_cell_counts.csv').set_index('cancer')
    for co in args.cancers:
        axes=AXES+(['stellate'] if args.stellate else []);tag=co+('_stellate' if args.stellate else '')
        audit,fields=select_cells(co,args.source,args.stellate);cells=audit[audit.included].copy()
        counts=cells.axis.value_counts()
        for axis in AXES:
            expected_axis='fibroblast' if axis=='CAF' else axis
            if counts.get(axis,0)!=expected.loc[co,expected_axis]:raise ValueError(f'Unexpected {co} {axis} cell count')
        if args.stellate and counts.get('stellate',0)!=5284:raise ValueError('Unexpected stellate count')
        audit.to_csv(args.output/f'{tag}_cell_audit.csv.gz',index=False)
        cells.to_csv(args.output/f'{tag}_selected_cells.csv.gz',index=False)
        cells.groupby(['axis']+fields,dropna=False).size().reset_index(name='n_cells').to_csv(args.output/f'{tag}_annotation_counts.csv',index=False)
        print('Selected',tag,len(cells),'cells',counts.to_dict(),flush=True)
        if args.select_only:continue
        genes=(HERE/f'manifests/{co}_reference_genes.txt').read_text().splitlines()
        if co in MATRICES:pool=stream_pool(co,cells,genes,args.source,axes)
        elif co=='PAAD':pool=pancreas_pool(cells,args.source,axes)
        else:pool=gastric_pool(cells,args.source,axes)
        if set(pool.index)!=set(genes):raise ValueError('Full reference gene universe changed')
        pool=pool.loc[genes]
        if (pool.sum(axis=0)<=0).any():raise ValueError('Empty reference population')
        full=(1-len(pool)*1e-8)*(pool/pool.sum())+1e-8
        modeled=(HERE/f'manifests/{co}_modeled_genes.txt').read_text().splitlines()
        phi=full.loc[modeled];phi=phi/phi.sum()
        if not np.allclose(phi.sum(),1) or not (phi.to_numpy()>0).all():raise ValueError('Invalid reference probabilities')
        pool.to_csv(args.output/f'{tag}_UMI_pools.tsv.gz',sep='\t',index_label='gene')
        phi.to_csv(args.output/f'{tag}_phi.tsv.gz',sep='\t',index_label='gene')
        (args.output/f'{tag}_settings.json').write_text(json.dumps({'cells':len(cells),'full_genes':len(pool),'modeled_genes':len(phi),'epsilon':1e-8,'equal_donor_weighting':False,'downsampling':False},indent=2))

if __name__=='__main__':main()
