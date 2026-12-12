"""Reproduce Supplementary Table S18. Reactome pathway candidates in G1 and G2.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 statsmodels==0.14.4 openpyxl==3.1.5
Run:
    python table_s18.py

Required inputs relative to this script:
    data/reactome_scores_original.csv.gz: patient GSVA scores for 1,454 original Reactome sets.
    data/s18_workbook_style.json: Excel header text, cell formatting and dimensions; no result cells.

Statistics are recalculated from processed inputs. GSVA, ESTIMATE, classifiers,
and BayesPrism are not rerun. Raw reads and full single-cell matrices are not needed.
Outputs: output/S18/ (S18.html, S18.tsv, S18.csv, and full-precision values).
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
OUTPUT_DIR = Path(__file__).parent / 'output' / 'S18'
TABLE_ID = 'S18'
CAPTION = 'Supplementary Table S18. Reactome pathway candidates in G1 and G2.'
HEADERS = ['Group', 'Pathway', 'Qualifying cohorts']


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
    if TABLE_ID=='S18':
        export_s18_workbook(rows)
    print('Created',TABLE_ID,'in',OUTPUT_DIR)


def export_s18_workbook(rows):
    spec=json.loads((DATA_DIR/'s18_workbook_style.json').read_text(encoding='utf-8'))
    wb=Workbook();ws=wb.active;ws.title='S18'
    for d in spec['cells']:
        value=d.get('value') if d['row']<9 else rows[d['row']-9][d['col']-1]
        c=ws.cell(d['row'],d['col'],value)
        c.number_format=d['number_format']
        c.font=Font(name=d['font_name'],size=d['font_size'],bold=d['bold'],italic=d['italic'],color=d['font_color'] or '000000')
        c.alignment=Alignment(wrap_text=d['wrap'],horizontal=d['horizontal'],vertical=d['vertical'])
        if d['fill'] and d['fill']!='00000000':c.fill=PatternFill('solid',fgColor=d['fill'])
    counts={g:sum(r[0]==g for r in rows)for g in GROUPS}
    both={g:sum(r[0]==g and r[2]=='TCGA and CPTAC' for r in rows)for g in GROUPS}
    ws['A5']=f"TCGA-derived candidates: G1, {counts['G1']} ({both['G1']} in both cohorts); G2, {counts['G2']} ({both['G2']} in both). Pathway names follow MSigDB Reactome identifiers."
    for x in spec['merges']:ws.merge_cells(x)
    for x,v in spec['widths'].items():ws.column_dimensions[x].width=v
    for x,v in spec['heights'].items():ws.row_dimensions[int(x)].height=v
    ws.freeze_panes=spec['freeze_panes'];ws.auto_filter.ref=spec['auto_filter']
    wb.save(OUTPUT_DIR/'Supplementary_Table_S18.xlsx')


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


def table_s18():
    screened=reactome_screen('reactome_scores_original.csv.gz')
    v=screened[screened.TCGA].sort_values(['group','pathway'])
    rows=[[r.group,r.pathway,'TCGA and CPTAC'if r.both else'TCGA only']for r in v.itertuples()]
    return rows,v


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    rows, values = table_s18()
    export_table(rows, values)
