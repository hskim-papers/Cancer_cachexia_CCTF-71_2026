"""Reproduce Supplementary Table S20. Retention of Reactome programs after CCTF-71 gene exclusion.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s20.py

Required inputs relative to this script:
    data/reactome_scores_original.csv.gz: patient GSVA scores for 1,454 original Reactome sets.
    data/reactome_scores_excluded.csv.gz: patient GSVA scores after CCTF-gene exclusion (1,450 sets).

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S20/ (S20.html, S20.tsv, S20.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S20'
TABLE_ID = 'S20'
CAPTION = 'Supplementary Table S20. Retention of Reactome programs after CCTF-71 gene exclusion.'
HEADERS = ['Group / direction', 'Stage', 'Original', 'After\nexclusion', 'Retained', 'Lost', 'New']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def bh(p):
    return multipletests(p, method='fdr_bh')[1]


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


def reactome_screen(filename):
    d=read(filename);paths=[c for c in d if c.startswith('REACTOME_')];records=[]
    for (ds,co),block in d[d.group.notna()].groupby(['dataset','cohort']):
        for node in sorted(block.group.unique()):
            x=block.loc[block.group.eq(node),paths].to_numpy();y=block.loc[~block.group.eq(node),paths].to_numpy()
            p=stats.mannwhitneyu(x,y,axis=0,alternative='two-sided',method='asymptotic').pvalue
            delta=np.median(x,axis=0)-np.median(y,axis=0)
            records.extend(dict(dataset=ds,group=node,pathway=path,P=pv,delta=de)for path,pv,de in zip(paths,p,delta))
    tests=pd.DataFrame(records);tests['q']=tests.groupby('dataset').P.transform(bh);frames=[]
    for name,sign in [('G1',1),('G2',-1)]:
        members=tests[tests.group.isin(GROUPS[name])].copy()
        members['qualifies']=(members.P<.05)&(members.q<.10)&(members.delta*sign>0)
        frame=members.groupby(['dataset','pathway']).qualifies.all().unstack('dataset').reset_index()
        frame['group']=name;frame['both']=frame.TCGA&frame.CPTAC;frames.append(frame)
    return pd.concat(frames,ignore_index=True)


def table_s20():
    original=reactome_screen('reactome_scores_original.csv.gz');excluded=reactome_screen('reactome_scores_excluded.csv.gz');records=[]
    for group in GROUPS:
        for label,column in [('TCGA','TCGA'),('Both cohorts','both')]:
            before=set(original[(original.group==group)&original[column]].pathway);after=set(excluded[(excluded.group==group)&excluded[column]].pathway)
            records.append(dict(group=group,direction='higher'if group=='G1'else'lower',stage=label,original=len(before),after=len(after),retained=len(before&after),lost=len(before-after),new=len(after-before)))
    v=pd.DataFrame(records)
    return [[r.group+' '+r.direction,r.stage,str(r.original),str(r.after),str(r.retained),str(r.lost),str(r.new)]for r in v.itertuples()],v


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s20()
    export_table(rows, values)
