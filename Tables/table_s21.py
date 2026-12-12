"""Reproduce Supplementary Table S21. Within-cancer comparisons of TAK1-dependent IKK/NF-κB activation scores between G1 members and nonmembers.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s21.py

Required inputs relative to this script:
    data/selected_pathway_scores.csv.gz: patient GSVA scores for the two illustrated pathways.
    data/pathway_bootstrap_states.json: PCG64 states from the original seed-42 bootstrap stream.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S21/ (S21.html, S21.tsv, S21.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S21'
TABLE_ID = 'S21'
CAPTION = 'Supplementary Table S21. Within-cancer comparisons of TAK1-dependent IKK/NF-κB activation scores between G1 members and nonmembers.'
HEADERS = ['Cohort', 'Cancer /\nmembers', 'Group\nn', 'Rest\nn', 'Members:\nmedian (IQR)', 'Nonmembers:\nmedian (IQR)', 'Median difference\n(95% CI)', 'Nominal\nMann–Whitney P']


def read(name):
    path = DATA_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f'Required input not found: {path}')
    return pd.read_csv(path)


def p_text(p):
    if p >= .001:
        return f'{p:.3f}'
    value, exponent = f'{p:.2e}'.split('e')
    exponent = str(int(exponent)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return value + ' × 10' + exponent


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


def pathway_contrasts(group):
    d=read('selected_pathway_scores.csv.gz');path=PATHWAYS[group]
    states=json.loads((DATA_DIR/'pathway_bootstrap_states.json').read_text(encoding='utf-8'))
    records=[]
    cancers=sorted({node.split(':')[0]for node in GROUPS[group]})
    for ds in COHORTS:
        for co in cancers:
            block=d[d.dataset.eq(ds)&d.cohort.eq(co)&d.subtype.notna()]
            subtypes=[node.split(':')[1]for node in GROUPS[group]if node.startswith(co+':')]
            x=block[block.subtype.isin(subtypes)][path].to_numpy();y=block[~block.subtype.isin(subtypes)][path].to_numpy()
            # Replay the recorded PCG64 state from the seeded revision analysis.
            rng=np.random.default_rng(42);rng.bit_generator.state=states[group+'|'+ds+'|'+co]
            lo,hi=bootstrap_difference(x,y,rng)
            records.append(dict(dataset=ds,cohort=co,members=' + '.join(subtypes),n1=len(x),n2=len(y),m1=np.median(x),q11=np.quantile(x,.25),q13=np.quantile(x,.75),
                                m2=np.median(y),q21=np.quantile(y,.25),q23=np.quantile(y,.75),delta=np.median(x)-np.median(y),low=lo,high=hi,
                                P=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic').pvalue))
    v=pd.DataFrame(records)
    rows=[[r.dataset,ORGANS[r.cohort]+'\n'+r.members,str(r.n1),str(r.n2),f'{r.m1:.3f}\n({r.q11:.3f} to {r.q13:.3f})',f'{r.m2:.3f}\n({r.q21:.3f} to {r.q23:.3f})',f'{r.delta:.3f}\n({r.low:.3f} to {r.high:.3f})',p_text(r.P)]for r in v.itertuples()]
    return rows,v


def table_s21():
    return pathway_contrasts('G1')


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s21()
    export_table(rows, values)
