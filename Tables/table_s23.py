"""Reproduce Supplementary Table S23. CPTAC tumor counts by cancer type and analysis step.

Run: python Tables/table_s23.py
Requires Python 3.9 or later and two files in Analysis/manifests/:
    reference_patients.csv: GSVA patients and final subtype labels.
    inference_patients.csv: BayesPrism patients and the evaluation flag.
Outputs: output/S23/S23.html, S23.tsv, S23.csv and S23_values.csv.
"""

import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = ROOT / 'Tables' / 'output' / 'S23'
TABLE_ID = 'S23'
CAPTION = 'Supplementary Table S23. CPTAC tumor counts by cancer type and analysis step.'
HEADERS = ['Cancer type', 'GSVA scoring', 'BayesPrism inference', 'Subtype comparisons']
CANCERS = {
    'COAD': 'Colon',
    'HNSC': 'Head and neck',
    'LUAD': 'Lung adenocarcinoma',
    'PAAD': 'Pancreatic',
    'STAD': 'Gastric',
}


def read_patients(name):
    # Analysis is in the repository root or beside the local reproduction folder.
    folder = ROOT / 'Analysis' / 'manifests'
    if not folder.is_dir():
        folder = ROOT.parent / 'Analysis' / 'manifests'
    patients = {}
    with (folder / name).open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            if row['dataset'] != 'CPTAC':
                continue
            key = (row['cohort'], row['patient'].strip())
            if key[0] not in CANCERS or not key[1] or key in patients:
                raise ValueError(f'Invalid or duplicate CPTAC patient in {name}: {key}')
            patients[key] = row
    if not patients:
        raise ValueError(f'No CPTAC patients in {name}')
    return patients


def table_s23():
    reference = read_patients('reference_patients.csv')
    inference = read_patients('inference_patients.csv')
    classified = {k: r['subtype'].strip() for k, r in reference.items() if r['subtype'].strip()}
    evaluated = {k: r['subtype'].strip() for k, r in inference.items()
                 if r['evaluation_patient'].strip().lower() == 'true'}
    if not inference.keys() <= reference.keys() or classified != evaluated:
        raise ValueError('Check the CPTAC patient lists and subtype labels across analysis steps.')

    rows = []
    for code, name in CANCERS.items():
        counts = [sum(cohort == code for cohort, _ in group)
                  for group in (reference, inference, classified)]
        rows.append([name, *counts])
    rows.append(['Total', len(reference), len(inference), len(classified)])
    return rows


def export_table(rows):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for suffix, delimiter in [('.csv', ','), ('.tsv', '\t'), ('_values.csv', ',')]:
        path = OUTPUT_DIR / (TABLE_ID + suffix)
        with path.open('w', encoding='utf-8-sig', newline='') as stream:
            csv.writer(stream, delimiter=delimiter).writerows([HEADERS, *rows])

    tags = []
    for i, row in enumerate([HEADERS, *rows]):
        tag = 'th' if i == 0 else 'td'
        cells = ''.join(f'<{tag}>{escape(str(value))}</{tag}>' for value in row)
        tags.append(f'<tr>{cells}</tr>')
    style = ('body{font:14px Arial;color:#111;margin:30px}table{border-collapse:collapse;width:100%}'
             'th,td{border-bottom:1px solid #bbb;padding:7px;text-align:left;vertical-align:top}'
             'th{background:#f2f2f2}h1{font-size:17px}tr:last-child{font-weight:bold}')
    page = (f'<!doctype html><meta charset="utf-8"><style>{style}</style>'
            f'<h1>{escape(CAPTION)}</h1><table>{"".join(tags)}</table>')
    (OUTPUT_DIR / 'S23.html').write_text(page, encoding='utf-8')
    print('Created', TABLE_ID, 'in', OUTPUT_DIR)


if __name__ == '__main__':
    export_table(table_s23())
