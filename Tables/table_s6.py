"""Reproduce Supplementary Table S6. Mean differences in final RNA fractions and updated-reference CCTF-71 contributions.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s6.py

Required inputs relative to this script:
    data/patient_rna_contributions.csv.gz: final six-cell fractions and updated-reference CCTF counts/contributions.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S6/ (S6.html, S6.tsv, S6.csv, and full-precision values).
S18 also creates Supplementary_Table_S18.xlsx.
Data snapshot: 12 December 2026.
"""

from pathlib import Path
import csv, html, itertools, json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

COHORTS = ['TCGA', 'CPTAC']
CANCERS = ['COAD', 'HNSC', 'LUAD', 'PAAD', 'STAD']
ORGANS = dict(zip(CANCERS, ['Colon', 'Head and neck', 'Lung', 'Pancreas', 'Gastric']))
AXES = ['malignant', 'CAF', 'myeloid', 'TNK', 'Bcell', 'endo']
CELL_LABELS = dict(zip(AXES, ['Tumor epithelial', 'Fibroblasts', 'Myeloid', 'T/NK', 'B cell', 'Endothelial']))
GROUPS = {'G1':['COAD:CMS1','LUAD:PI','STAD:EBV','STAD:MSI'], 'G2':['HNSC:Classical','LUAD:PP','STAD:CIN']}
PATHWAYS = {'G1':'REACTOME_TAK1_DEPENDENT_IKK_AND_NF_KAPPA_B_ACTIVATION', 'G2':'REACTOME_THE_NLRP3_INFLAMMASOME'}

DATA_DIR = Path(__file__).with_name('data')
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S6'
TABLE_ID = 'S6'
CAPTION = 'Supplementary Table S6. Mean differences in final RNA fractions and updated-reference CCTF-71 contributions.'
HEADERS = ['Cohort', 'Cancer', 'Measure', 'Contrast', 'n₁ / n₂', 'Mean Δ\n(pp)', '95% CI\n(pp)']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def export_table(rows, values):
    OUTPUT_DIR.mkdir(exist_ok=True)
    with (OUTPUT_DIR/(TABLE_ID+'.tsv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f,delimiter='\t').writerows([HEADERS]+rows)
    with (OUTPUT_DIR/(TABLE_ID+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f).writerows([HEADERS]+rows)
    if values is not None:
        values.to_csv(OUTPUT_DIR/(TABLE_ID+'_values.csv'),index=False)
    tags=[]
    for i,row in enumerate([HEADERS]+rows):
        tag='th' if i==0 else 'td'
        tags.append('<tr>'+''.join(f'<{tag}>{html.escape(str(v))}</{tag}>' for v in row)+'</tr>')
    style='body{font:14px Arial;color:#111;margin:30px}table{border-collapse:collapse;width:100%}th,td{border-bottom:1px solid #bbb;padding:7px;text-align:left;vertical-align:top;white-space:pre-line}th{background:#f2f2f2}h1{font-size:17px}'
    page='<!doctype html><meta charset="utf-8"><style>'+style+'</style><h1>'+html.escape(CAPTION)+'</h1><table>'+''.join(tags)+'</table>'
    (OUTPUT_DIR/(TABLE_ID+'.html')).write_text(page,encoding='utf-8')
    print('Created',TABLE_ID,'in',OUTPUT_DIR)


def bootstrap_difference(x,y,rng,mean=False,batch=500):
    # Independent resampling within each group; 5,000 percentile bootstrap replicates.
    x=np.asarray(x);y=np.asarray(y);fn=np.mean if mean else np.median;differences=[]
    for start in range(0,5000,batch):
        n=min(batch,5000-start)
        xx=x[rng.integers(0,len(x),(n,len(x)))];yy=y[rng.integers(0,len(y),(n,len(y)))]
        differences.extend(fn(xx,axis=1)-fn(yy,axis=1))
    return np.quantile(differences,[.025,.975])


def table_s6():
    d=read('patient_rna_contributions.csv.gz');rng=np.random.default_rng(42);records=[]
    definitions=[('COAD','CAF','theta_final','CMS4','CMS2','Fibroblast RNA fraction'),('STAD','malignant','theta_final','GS','CIN','Epithelial RNA fraction'),('COAD','CAF','updated_pct','CMS4','CMS2','Fibroblast CCTF contribution')]
    for ds in COHORTS:
        for co,axis,metric,s1,s2,label in definitions:
            block=d[d.dataset.eq(ds)&d.cohort.eq(co)&d.axis.eq(axis)]
            x=block[block.subtype.eq(s1)][metric].to_numpy();y=block[block.subtype.eq(s2)][metric].to_numpy()
            if metric=='theta_final':x=x*100;y=y*100
            lo,hi=bootstrap_difference(x,y,rng,mean=True)
            records.append(dict(dataset=ds,cohort=co,measure=label,s1=s1,s2=s2,n1=len(x),n2=len(y),delta=x.mean()-y.mean(),low=lo,high=hi))
    v=pd.DataFrame(records)
    return [[r.dataset,ORGANS[r.cohort],r.measure,r.s1+' − '+r.s2,f'{r.n1} / {r.n2}',f'{r.delta:.1f}',f'{r.low:.1f} to {r.high:.1f}']for r in v.itertuples()],v


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s6()
    export_table(rows, values)
