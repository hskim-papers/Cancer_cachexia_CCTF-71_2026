"""Reproduce Supplementary Table S16. Sensitivity of cross-cancer group selection to q and correlation thresholds.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s16.py

Required inputs relative to this script:
    data/cctf_scores_classified.csv: patient GSVA scores and final subtype labels.
    data/cctf_gene_profiles.csv: subtype median within-cancer z-scores for 70 genes.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S16/ (S16.html, S16.tsv, S16.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S16'
TABLE_ID = 'S16'
CAPTION = 'Supplementary Table S16. Sensitivity of cross-cancer group selection to q and correlation thresholds.'
HEADERS = ['q <', 'ρ ≥', 'Group', 'Eligible\nn', 'Groups\nn', 'Max.\nsize', 'Original\nretained', 'Largest qualifying group(s)']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def bh(p):
    return multipletests(p, method='fdr_bh')[1]


def node_label(node):
    cancer, subtype = node.split(':', 1)
    return ORGANS[cancer] + ' ' + subtype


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


def score_tests():
    d=read('cctf_scores_classified.csv');rows=[]
    for (dataset,cancer),block in d.groupby(['dataset','cohort']):
        for node,x in block.groupby('group'):
            y=block[~block.group.eq(node)]
            p=stats.mannwhitneyu(x.gsva,y.gsva,alternative='two-sided',method='asymptotic').pvalue
            rows.append(dict(dataset=dataset,cohort=cancer,group=node,p=p,delta_median=x.gsva.median()-y.gsva.median()))
    tests=pd.DataFrame(rows);tests['q']=tests.groupby('dataset').p.transform(bh)
    return tests


def correlation_matrices():
    profiles=read('cctf_gene_profiles.csv')
    return {dataset:d.set_index('group').drop(columns='dataset').T.corr(method='spearman') for dataset,d in profiles.groupby('dataset')}


def qualifying_groups(tests,matrices,q=.10,rho=.20):
    records=[];summaries=[]
    for group,sign in [('G1',1),('G2',-1)]:
        eligible=[]
        for node,d in tests.groupby('group'):
            if set(d.dataset)==set(COHORTS) and (d.q<q).all() and (d.delta_median*sign>0).all():eligible.append(node)
        found=[]
        for size in range(2,len(eligible)+1):
            for members in itertools.combinations(sorted(eligible),size):
                if len({m.split(':')[0] for m in members})<2:continue
                if all(matrices[ds].loc[a,b]>=rho for a,b in itertools.combinations(members,2) for ds in COHORTS):found.append(members)
        found=sorted(found,key=lambda x:(-len(x),x))
        for members in found:
            records.append(dict(group=group,direction='Higher' if sign==1 else 'Lower',members='|'.join(members),n=len(members)))
        maximum=max(map(len,found),default=0)
        summaries.append(dict(q=q,rho=rho,group=group,eligible_n=len(eligible),groups_n=len(found),max_size=maximum,
                              retained=tuple(sorted(GROUPS[group])) in found,
                              largest=' / '.join('; '.join(node_label(n) for n in m) for m in found if len(m)==maximum)))
    return pd.DataFrame(records),pd.DataFrame(summaries)


def table_s16():
    tests=score_tests();matrices=correlation_matrices();frames=[]
    for q in [.01,.05,.10,.15]:
        for rho in [.20,.30,.40]:
            _,summaries=qualifying_groups(tests,matrices,q,rho);frames.append(summaries)
    v=pd.concat(frames).sort_values(['q','group','rho'])
    return [[f'{r.q:.2f}',f'{r.rho:.2f}',r.group,str(r.eligible_n),str(r.groups_n),str(r.max_size),'Yes'if r.retained else'No',r.largest]for r in v.itertuples()],v


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s16()
    export_table(rows, values)
