"""Reproduce Supplementary Table S14. Pancreatic CCTF-71 RNA contributions after addition of 5,284 stellate cells.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s14.py

Required inputs relative to this script:
    data/patient_rna_contributions.csv.gz: final six-cell fractions and updated-reference CCTF counts/contributions.
    data/pancreas_seven_cell_patients.csv: BayesPrism outputs from the reference with stellate cells added.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S14/ (S14.html, S14.tsv, S14.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S14'
TABLE_ID = 'S14'
CAPTION = 'Supplementary Table S14. Pancreatic CCTF-71 RNA contributions after addition of 5,284 stellate cells.'
HEADERS = ['Cohort', 'Subtype', 'n', 'Tumor\nepithelial', 'Fibro-\nblasts', 'Myeloid', 'T/NK', 'B cell', 'Endo-\nthelial', 'Stellate']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def pct_text(x):
    return '<0.1' if 0 < x < .1 else f'{x:.1f}'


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


def pancreas_table(seven=False):
    original=read('patient_rna_contributions.csv.gz');original=original[original.cohort.eq('PAAD')]
    if seven:
        meta=original[['dataset','cohort','patient','subtype']].drop_duplicates()
        d=read('pancreas_seven_cell_patients.csv').merge(meta,on=['dataset','cohort','patient'],validate='many_to_one')
    else:d=original
    axes=AXES+(['stellate']if seven else[])
    means=d.groupby(['dataset','subtype','axis']).updated_pct.mean();rows=[]
    for ds in COHORTS:
        for subtype in ['ADEX','Immunogenic','Progenitor','Squamous']:
            n=d[d.dataset.eq(ds)&d.subtype.eq(subtype)].patient.nunique()
            rows.append([ds,subtype,str(n),*[pct_text(means.loc[(ds,subtype,axis)])for axis in axes]])
    return rows,means.rename('mean_pct').reset_index()


def table_s14():
    return pancreas_table(seven=True)


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s14()
    export_table(rows, values)
