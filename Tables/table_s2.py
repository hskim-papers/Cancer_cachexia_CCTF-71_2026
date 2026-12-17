"""Reproduce Supplementary Table S2. Clinical covariate-adjusted ANCOVA of CCTF-71 GSVA scores.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s2.py

Required inputs relative to this script:
    data/patient_covariates.csv: patient GSVA, subtype, age, sex, stage, HPV and independent purity.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S2/ (S2.html, S2.tsv, S2.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S2'
TABLE_ID = 'S2'
CAPTION = 'Supplementary Table S2. Clinical covariate-adjusted ANCOVA of CCTF-71 GSVA scores.'
HEADERS = ['Cohort', 'Cancer\ntype', 'Classified\nn*', 'Analyzed\nn†', 'ANCOVA\nP', 'BH q']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def bh(p):
    return multipletests(p, method='fdr_bh')[1]


def p_text(p):
    if p >= .001:
        return f'{p:.5f}'
    value, exponent = f'{p:.2e}'.split('e')
    exponent = str(int(exponent)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return value + ' × 10' + exponent


def ordered(frame, extra=()):
    d = frame.copy()
    d['_dataset'] = d.dataset.map({x:i for i,x in enumerate(COHORTS)})
    d['_cancer'] = d.cohort.map({x:i for i,x in enumerate(CANCERS)})
    return d.sort_values(['_dataset','_cancer',*extra]).drop(columns=['_dataset','_cancer'])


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


def subtype_model(d,variables):
    levels=sorted(d.subtype.unique());G=np.column_stack([d.subtype.eq(x).to_numpy(float)for x in levels]);cols=[]
    for variable in variables:
        if d[variable].nunique()<2:continue
        if variable in ['age_years','purity']:
            scale=10 if variable=='age_years' else .1;cols.append((d[variable].to_numpy()-d[variable].mean())/scale)
        else:
            for level in sorted(d[variable].unique())[1:]:cols.append(d[variable].eq(level).to_numpy(float))
    Z=np.column_stack(cols)if cols else np.zeros((len(d),0));X=np.c_[G,Z]
    if np.linalg.matrix_rank(X)!=X.shape[1]:raise ValueError('Rank-deficient model')
    # Reproduce the covariance estimator used for the reported omnibus P values.
    fit=sm.OLS(d.gsva.to_numpy(),X).fit(cov_type='HC3',use_t=True)
    L=np.zeros((len(levels)-1,len(fit.params)));L[:,0]=-1
    for j in range(len(levels)-1):L[j,j+1]=1
    return float(fit.wald_test(L,use_f=True,scalar=True).pvalue)


def model_table(purity=False):
    d=read('patient_covariates.csv');records=[]
    if purity:d=d[d.dataset.eq('TCGA')]
    for (ds,co),block in d.groupby(['dataset','cohort']):
        variables=['purity'] if purity else ['age_years','sex','stage']+(['HPV']if ds=='TCGA'and co=='HNSC'else[])
        complete=block.dropna(subset=variables)
        records.append(dict(dataset=ds,cohort=co,classified_n=len(block),n=len(complete),P=subtype_model(complete,variables)))
    v=pd.DataFrame(records);v['q']=bh(v.P);v=ordered(v)
    rows=[]
    for r in v.itertuples():
        cancer=r.cohort if r.dataset=='TCGA' else {'COAD':'Colon','HNSC':'HNSCC','LUAD':'Lung','PAAD':'PDAC','STAD':'Gastric'}[r.cohort]
        if purity:rows.append([cancer,str(r.n),p_text(r.P),p_text(r.q)])
        else:rows.append([r.dataset,cancer,str(r.classified_n),str(r.n),p_text(r.P),p_text(r.q)])
    return rows,v


def table_s2():
    return model_table()


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s2()
    export_table(rows, values)
