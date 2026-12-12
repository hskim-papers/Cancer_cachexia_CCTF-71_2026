"""Reproduce Supplementary Table S17. CCTF-71 GSVA contrasts after adjustment for ESTIMATE immune and stromal scores.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s17.py

Required inputs relative to this script:
    data/patient_estimate_scores.csv: patient CCTF GSVA, ImmuneScore, StromalScore and subtype.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S17/ (S17.html, S17.tsv, S17.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S17'
TABLE_ID = 'S17'
CAPTION = 'Supplementary Table S17. CCTF-71 GSVA contrasts after adjustment for ESTIMATE immune and stromal scores.'
HEADERS = ['Cohort', 'Subtype', 'Group', 'n subtype\n/ rest', 'Adjusted mean\ndifference', 'P', 'BH q']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def bh(p):
    return multipletests(p, method='fdr_bh')[1]


def p_text(p):
    if p >= .001:
        return f'{p:.3f}'
    value, exponent = f'{p:.2e}'.split('e')
    exponent = str(int(exponent)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return value + ' × 10' + exponent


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


def table_s17():
    d=read('patient_estimate_scores.csv');records=[]
    for (ds,co),block in d.groupby(['dataset','cohort']):
        levels=sorted(block.subtype.unique());G=np.column_stack([block.subtype.eq(s).to_numpy(float)for s in levels])
        Z=block[['ImmuneScore','StromalScore']].to_numpy();Z=(Z-Z.mean(axis=0))/Z.std(axis=0,ddof=1)
        fit=sm.OLS(block.gsva.to_numpy(),np.c_[G,Z]).fit(cov_type='HC3',use_t=True);weights=G.sum(axis=0)
        for i,subtype in enumerate(levels):
            contrast=np.zeros(len(fit.params));contrast[:len(levels)]=-weights/(len(block)-weights[i]);contrast[i]=1
            test=fit.t_test(contrast)
            records.append(dict(dataset=ds,cohort=co,subtype=subtype,group=co+':'+subtype,n=int(weights[i]),rest_n=int(len(block)-weights[i]),
                                effect=float(np.asarray(test.effect).item()),P=float(np.asarray(test.pvalue).item())))
    v=pd.DataFrame(records);v['q']=v.groupby('dataset').P.transform(bh);rows=[]
    for ds in COHORTS:
        for group,nodes in GROUPS.items():
            for node in nodes:
                r=v[v.dataset.eq(ds)&v.group.eq(node)].iloc[0]
                rows.append([ds,node_label(node),group,f'{r.n} / {r.rest_n}',f'{r.effect:.3f}',p_text(r.P),p_text(r.q)])
    return rows,v


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s17()
    export_table(rows, values)
