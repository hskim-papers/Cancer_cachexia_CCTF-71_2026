"""Reproduce Figure 4.

Install (tested with Python 3.13.1):
    python -m pip install numpy==2.1.3 pandas==2.2.3 scipy==1.15.1 matplotlib==3.10.0 statsmodels==0.14.4 Pillow==11.1.0
Run:
    python figure4.py

Required inputs beside this script:
    figure4_data.csv.gz: metadata and two Full__REACTOME_* score columns.

Patient-level pathway GSVA scores are supplied; GSVA is not rerun.
The script recalculates Kruskal-Wallis tests, epsilon-squared and within-panel Holm tests.
Panel A is preserved as editable vector artwork inside this file.
Install lxml==6.1.3 in addition to the packages above.

Output: Figure_4_output/ (SVG, PDF, 600-dpi PNG and statistical results).
The complete Figure 4 is SVG; its B/C panels also have PDF and PNG outputs.
Data snapshot: 12 December 2026.
"""

from pathlib import Path


import argparse


import hashlib


import json


import platform


import re


import xml.etree.ElementTree as ET


import numpy as np


import pandas as pd


import matplotlib


import matplotlib.pyplot as plt


from matplotlib.ticker import MaxNLocator


from matplotlib.transforms import blended_transform_factory


from PIL import Image


def configure(root, cfg):
    plt.style.use(STYLE)
    fonts = cfg['fonts']
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': fonts['family'],
        'font.size': fonts['base'], 'figure.autolayout': False, 'axes.grid': False,
        'axes.linewidth': .55, 'axes.edgecolor': '#444444', 'axes.spines.top': False, 'axes.spines.right': False,
        'axes.spines.bottom': True, 'axes.spines.left': True,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'svg.hashsalt': 'figureS1-cachexia', 'savefig.bbox': None,
        'xtick.direction': 'out', 'ytick.direction': 'out'})


def stars(p):
    if not np.isfinite(p) or not 0 <= p <= 1:
        raise ValueError('Invalid P value')
    return '****' if p < .0001 else '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else 'ns'


def kw_label(p, dataset, letter, cfg):
    """Use font-safe ordinary text, including e-notation, without mathtext."""
    panel_id = dataset + ':' + letter
    if panel_id not in cfg['annotations'].get('KW_numeric_panels', []):
        return 'KW ' + stars(p)
    if not np.isfinite(p) or not 0 < p <= 1:
        raise ValueError('Numeric KW labels require a finite positive P value')
    if p >= .001:
        return f'KW P = {p:.4f}'
    return f'KW P = {p:.2e}'


def text_inches(fig, x, y, text, **kwargs):
    width, height = fig.get_size_inches()
    return fig.text(x / width, y / height, text, **kwargs)


def axes_inches(fig, rect):
    width, height = fig.get_size_inches()
    x, y, w, h = rect
    return fig.add_axes([x / width, y / height, w / width, h / height])


def heading(fig, offset, height, letter, title, cfg, color='#111111'):
    """Keep each panel heading in one ordinary, editable SVG text element."""
    text_inches(fig, .08, offset + height - .10, letter,
                fontsize=cfg['fonts']['panel_letter'], fontweight='bold', va='top')
    artist = text_inches(fig, .34, offset + height - .12, title, color='#111111',
                fontsize=cfg['fonts']['panel_title'], fontweight='normal', va='top', parse_math=False)
    artist.set_gid('panel-heading-' + letter)


def bracket_levels(records, order):
    occupied, placed = [], []
    for record in sorted(records, key=lambda r: (abs(order.index(r['s1']) - order.index(r['s2'])), r['s1'])):
        a, b = sorted([order.index(record['s1']), order.index(record['s2'])])
        level = 0
        while level < len(occupied) and any(not (b < left - .2 or a > right + .2) for left, right in occupied[level]):
            level += 1
        if level == len(occupied):
            occupied.append([])
        occupied[level].append((a, b))
        placed.append((a, b, record['p_holm'], level))
    return placed, len(occupied)


def space_pairwise_annotations(fig, axes, panel, cfg, spec, patients, pairs, dataset):
    """Reserve an annotation band with gaps in physical points, not score units."""
    results = []
    members = spec['groups'][panel['group_label']]
    cancers = [c for c in cfg['cancers'] if any(m.startswith(c['code'] + ':') for m in members)]
    for ax, cancer in zip(axes, cancers):
        # Preserve the chart top and add a little height below it for the data.
        pos = ax.get_position()
        extra = cfg['annotations']['chart_extend_bottom_in'] / fig.get_size_inches()[1]
        ax.set_position([pos.x0, pos.y0 - extra, pos.width, pos.height + extra])
        block = patients.loc[patients.dataset.eq(dataset) & patients.cohort.eq(cancer['code'])]
        field = 'Full__' + panel['pathway']
        selected = pairs.loc[pairs.dataset.eq(dataset) & pairs.cohort.eq(cancer['code']) & pairs.pathway.eq(panel['pathway'])]
        if not cfg['annotations']['show_ns']:
            selected = selected.loc[selected.p_holm.lt(cfg['annotations']['pairwise_alpha'])]
        placed, levels = bracket_levels(selected.to_dict('records'), cancer['subtypes']) if cfg['annotations']['show_pairwise_brackets'] else ([], 0)
        chart_pt = ax.get_position().height * fig.get_size_inches()[1] * 72
        font_pt = cfg['fonts']['significance']
        ann = cfg['annotations']
        tip_pt, label_gap_pt, line_gap_pt = ann['bracket_tip_pt'], ann['label_gap_pt'], ann['lane_gap_pt']
        top_margin_pt, data_gap_pt = ann['top_margin_pt'], ann['data_gap_pt']
        lane_pt = tip_pt + label_gap_pt + font_pt + line_gap_pt
        first_top_pt = chart_pt - top_margin_pt - label_gap_pt - font_pt - max(0, levels - 1) * lane_pt
        data_top = (first_top_pt - tip_pt - data_gap_pt) / chart_pt
        if data_top <= ann['minimum_data_fraction']:
            raise ValueError('Insufficient chart height for readable data and annotation spacing')
        minimum, maximum = float(block[field].min()), float(block[field].max())
        span = max(maximum - minimum, .1)
        lo = minimum - span * .05
        ax.set_ylim(lo, lo + (maximum - lo) / data_top)
        transform = blended_transform_factory(ax.transData, ax.transAxes)
        texts, lines = [], []
        for a, b, pvalue, level in placed:
            y = (first_top_pt + level * lane_pt) / chart_pt
            line, = ax.plot([a, a, b, b], [y - tip_pt / chart_pt, y, y, y - tip_pt / chart_pt],
                transform=transform, color='#222222', lw=cfg['annotations']['bracket_linewidth'], zorder=5)
            text = ax.text((a + b) / 2, y + label_gap_pt / chart_pt, stars(pvalue),
                transform=transform, ha='center', va='bottom', fontsize=font_pt, color='#111111', zorder=6)
            lines.append(line)
            texts.append(text)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        text_boxes = [text.get_window_extent(renderer) for text in texts]
        line_boxes = [line.get_window_extent(renderer) for line in lines]
        text_collisions = sum(a.overlaps(b) for i, a in enumerate(text_boxes) for b in text_boxes[i + 1:])
        line_collisions = sum(a.overlaps(b) for a in text_boxes for b in line_boxes)
        if text_collisions or line_collisions:
            raise RuntimeError(f"Annotation collision in {cancer['code']}: {text_collisions}, {line_collisions}")
        results.append({'dataset': dataset, 'group': panel['group_label'], 'cohort': cancer['code'], 'labels': len(texts),
            'lanes': levels, 'lane_spacing_pt': lane_pt, 'label_line_gap_pt': label_gap_pt,
            'text_text_collisions': int(text_collisions), 'text_line_collisions': int(line_collisions),
            'annotation_lowest_tip_above_highest_patient_pt': data_gap_pt})
    return results


def draw_pathway(fig, offset, height, letter, dataset, panel, cfg, spec, patients, kw, pairs, records):
    group = panel['group_label']
    color = cfg['group_colors'][group]
    heading(fig, offset, height, letter, f"{group} | {panel['label']}", cfg, color)
    members = spec['groups'][group]
    cancers = [c for c in cfg['cancers'] if any(m.startswith(c['code'] + ':') for m in members)]
    if len(cancers) != 3:
        raise ValueError('This layout expects three cancer types in each illustrated group')
    width = float(fig.get_size_inches()[0])
    scale = width / 7.0
    fonts, box, ann = cfg['fonts'], cfg['boxplot'], cfg['annotations']
    field = 'Full__' + panel['pathway']
    for column, cancer in enumerate(cancers):
        code, order = cancer['code'], cancer['subtypes']
        ax = axes_inches(fig, ((.51 + column * 2.20) * scale, offset + .95, 1.77 * scale, height - 1.52))
        block = patients.loc[patients.dataset.eq(dataset) & patients.cohort.eq(code)]
        arrays = [block.loc[block.subtype.eq(subtype), field].to_numpy() for subtype in order]
        if any(len(a) == 0 or not np.isfinite(a).all() for a in arrays):
            raise ValueError('Empty or non-finite plotted subtype scores')
        selected = {m.split(':')[1] for m in members if m.startswith(code + ':')}
        rng = np.random.default_rng(cfg['random_seed'])
        if box['show_points']:
            for position, (subtype, values) in enumerate(zip(order, arrays)):
                ax.scatter(position + rng.uniform(-box['jitter'], box['jitter'], len(values)), values,
                    s=box['point_size'], alpha=box['point_alpha'], lw=0,
                    color=box['point_color'], zorder=1, rasterized=False)
        boxes = ax.boxplot(arrays, positions=range(len(arrays)), widths=box['width'],
            whis=box['whisker_IQR'], showfliers=False, patch_artist=True,
            medianprops={'color': '#111111', 'linewidth': box['median_linewidth']},
            boxprops={'linewidth': box['edge_linewidth'], 'edgecolor': '#444444'},
            whiskerprops={'linewidth': box['edge_linewidth'], 'color': '#444444'},
            capprops={'linewidth': box['edge_linewidth'], 'color': '#444444'})
        for patch, subtype in zip(boxes['boxes'], order):
            patch.set_facecolor(color if subtype in selected else box['other_fill'])
            patch.set_alpha(box['fill_alpha'])
            if subtype in selected:
                patch.set_hatch(box['selected_hatch'][group])
        test = kw.loc[kw.dataset.eq(dataset) & kw.cohort.eq(code) & kw.pathway.eq(panel['pathway'])].iloc[0]
        kval = float(test['p'])
        epsilon = float(test['H'])/(int(test['n'])-1)
        if int(test['n']) != sum(len(a) for a in arrays) or not np.isclose(epsilon, test['epsilon_squared']):
            raise ValueError('Effect size or sample count mismatch')
        kw_text = kw_label(kval, dataset, letter, cfg) + f'; ε² = {epsilon:.3f}'
        project = 'TCGA' if dataset == 'TCGA' else cancer['cptac_project']
        title = cancer['shared_label'] + ' / ' + project + '\n' + kw_text
        ax.set_title(title, fontsize=fonts['cancer_title'], fontweight='normal', pad=5, parse_math=False)
        ax.title.set_gid('plot-title-' + letter + '-' + code)
        labels = [subtype + (f'\n(n={len(values)})' if ann['show_sample_sizes'] else '') for subtype, values in zip(order, arrays)]
        ax.set_xticks(range(len(arrays)), labels, rotation=ann['subtype_rotation_degrees'],
                      ha='right', rotation_mode='anchor', fontsize=fonts['subtype'])
        ax.tick_params(axis='x', length=2, width=.6, pad=5)
        ax.tick_params(axis='y', labelsize=fonts['base'], length=3, width=.6, pad=2)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
        for tick, subtype in zip(ax.get_xticklabels(), order):
            if subtype in selected:
                tick.set_color('#111111')
                tick.set_fontweight('bold')
        ax.set_ylabel('GSVA score' if column == 0 else '', fontsize=fonts['axis_label'], labelpad=4)
        selected_pairs = pairs.loc[pairs.dataset.eq(dataset) & pairs.cohort.eq(code) & pairs.pathway.eq(panel['pathway'])]
        if not ann['show_ns']:
            selected_pairs = selected_pairs.loc[selected_pairs.p_holm.lt(ann['pairwise_alpha'])]
        placed, nlevels = bracket_levels(selected_pairs.to_dict('records'), order) if ann['show_pairwise_brackets'] else ([], 0)
        ax.set_xlim(-.5, len(arrays) - .5)
        records.append({'dataset': dataset, 'cohort': code, 'pathway': panel['pathway'],
            'selected_group': group, 'n_patients': int(sum(len(a) for a in arrays)),
            'n_selected_subtypes': len(selected), 'n_pairwise_brackets': len(placed), 'KW_p': kval,
            'KW_H': float(test['H']), 'rank_epsilon_squared': epsilon,
            'KW_panel': dataset + ':' + letter, 'KW_display_text': kw_text})
    reviews = space_pairwise_annotations(fig, fig.axes[-len(cancers):], panel, cfg, spec, patients, pairs, dataset)
    for record, review in zip(records[-len(cancers):], reviews):
        record.update({key: value for key, value in review.items() if key not in ['dataset', 'group', 'cohort']})


def polish_figure(fig, cfg, points=False):
    """Apply restrained typography while preserving numeric annotation text."""
    for ax in fig.axes:
        ax.title.set_fontweight('normal')
        ax.title.set_color('#111111')
        for item in ax.get_xticklabels() + ax.get_yticklabels():
            item.set_color('#111111')
        for spine in ax.spines.values():
            spine.set_color('#444444')
            spine.set_linewidth(.55)
        if points:
            for artist in ax.collections:
                if isinstance(artist, matplotlib.collections.PathCollection):
                    artist.set_facecolor(cfg['boxplot'].get('point_color', '#555555'))
                    artist.set_edgecolor('none')
                    artist.set_alpha(cfg['boxplot']['point_alpha'])
    for text in fig.texts:
        if text.get_text() not in ['A', 'B', 'C', 'Exploratory cross-cancer group selection']:
            text.set_color('#111111')
            text.set_fontweight('normal')


def merge_svg_title_lines(svg_path, title_centers):
    """Save each two-line axes title as one SVG text object with two line spans."""
    svg_ns = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', svg_ns)
    ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')
    ET.register_namespace('dc', 'http://purl.org/dc/elements/1.1/')
    ET.register_namespace('cc', 'http://creativecommons.org/ns#')
    ET.register_namespace('rdf', 'http://www.w3.org/1999/02/22-rdf-syntax-ns#')
    tree = ET.parse(svg_path)
    root = tree.getroot()
    found, reviews = set(), []
    for group in root.iter('{' + svg_ns + '}g'):
        gid = group.get('id')
        if gid not in title_centers:
            continue
        lines = group.findall('{' + svg_ns + '}text')
        if len(lines) != 2 or any(len(line) for line in lines):
            raise RuntimeError('Expected two ordinary text lines for ' + gid)
        x = title_centers[gid]
        style = re.sub(r'(?:^|;)\s*text-anchor\s*:[^;]*', '', lines[0].get('style', '')).strip().strip(';')
        text = ET.Element('{' + svg_ns + '}text', {
            'style': style + '; text-anchor: middle',
            'x': f'{x:.8f}', 'xml:space': 'preserve', 'data-role': 'editable-plot-title'})
        labels = []
        for line in lines:
            transform = line.get('transform', '')
            match = re.fullmatch(r'translate\(\s*([-+0-9.eE]+)[,\s]+([-+0-9.eE]+)\s*\)', transform)
            if match is None:
                raise RuntimeError('Unsupported SVG title transform: ' + transform)
            y = float(match.group(2))
            if not labels:
                text.set('y', f'{y:.8f}')
            span = ET.SubElement(text, '{' + svg_ns + '}tspan', {'x': f'{x:.8f}', 'y': f'{y:.8f}'})
            span.text = line.text or ''
            labels.append(span.text)
            group.remove(line)
        group.insert(0, text)
        found.add(gid)
        reviews.append({'id': gid, 'text_objects': 1, 'lines': labels})
    if found != set(title_centers):
        raise RuntimeError('SVG title grouping did not cover every plotted title')
    tree.write(svg_path, encoding='utf-8', xml_declaration=True)
    return reviews


def save(fig, output, name, cfg, records):
    polish_figure(fig, cfg, points=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    outside, fonts = [], []
    hidden_ticks = set()
    for ax in fig.axes:
        if not ax.axison:
            hidden_ticks.update(ax.get_xticklabels())
            hidden_ticks.update(ax.get_yticklabels())
            continue
        lo, hi = sorted(ax.get_xlim())
        hidden_ticks.update(t for t in ax.get_xticklabels() if not lo <= t.get_position()[0] <= hi)
        lo, hi = sorted(ax.get_ylim())
        hidden_ticks.update(t for t in ax.get_yticklabels() if not lo <= t.get_position()[1] <= hi)
    for item in fig.findobj(match=matplotlib.text.Text):
        if not item.get_visible() or not item.get_text().strip() or item in hidden_ticks:
            continue
        fonts.append(float(item.get_fontsize()))
        box = item.get_window_extent(renderer)
        if box.x0 < -.5 or box.y0 < -.5 or box.x1 > fig.bbox.width + .5 or box.y1 > fig.bbox.height + .5:
            outside.append(item.get_text())
    if outside:
        raise RuntimeError(f'{name}: text outside canvas: {outside}')
    title_centers = {ax.title.get_gid(): float(ax.title.get_transform().transform(ax.title.get_position())[0] * 72 / fig.dpi)
                     for ax in fig.axes if ax.title.get_gid() and ax.title.get_gid().startswith('plot-title-')}
    svg_title_reviews = []
    for extension in cfg['figure']['formats']:
        if extension == 'tiff':
            continue
        options = {'facecolor': 'white', 'bbox_inches': None}
        if extension == 'png':
            options['dpi'] = cfg['figure']['dpi']
        if extension in ['pdf', 'svg']:
            options['metadata'] = {'Title': name}
        fig.savefig(output / f'{name}.{extension}', **options)
        if extension == 'svg':
            svg_title_reviews = merge_svg_title_lines(output / f'{name}.svg', title_centers)
    if 'tiff' in cfg['figure']['formats']:
        png = output / f'{name}.png'
        if not png.exists():
            fig.savefig(png, dpi=cfg['figure']['dpi'], facecolor='white', bbox_inches=None)
        with Image.open(png) as im:
            im.convert('RGB').save(output / f'{name}.tiff', compression='tiff_lzw', dpi=(cfg['figure']['dpi'],) * 2)
    fig.savefig(output / f'{name}_preview.png', dpi=cfg['figure']['preview_dpi'], facecolor='white', bbox_inches=None)
    records.append({'name': name, 'size_inches': [float(x) for x in fig.get_size_inches()],
                    'min_visible_font_pt': min(fonts), 'text_outside_canvas': outside,
                    'svg_title_reviews': svg_title_reviews})
    plt.close(fig)


def main():
    root = Path(__file__).resolve().parent
    cfg, spec, output = SETTINGS, ANALYSIS, OUTPUT_DIR
    output.mkdir(parents=True, exist_ok=True)
    configure(root, cfg)
    patients = pd.read_csv(root/'figure4_data.csv.gz')
    kw, pairs = calculate_tests(patients, spec)
    dataset = spec['dataset']
    if set(patients.dataset) != {dataset}:
        raise ValueError('The plotting package requires only the specified cohort')
    if not np.allclose(kw.epsilon_squared, kw.H/(kw.n-1), rtol=1e-12):
        raise ValueError('Effect sizes do not match H/(n-1)')
    sizes, panels = cfg['figure'], spec['panels']
    pheight = sizes['pathway_panel_height_in']
    if len(panels) != 2 or abs(sizes['height_in']-2*pheight) > 1e-8:
        raise ValueError('Combined panel height is inconsistent')
    records, displayed, layout_reviews = [], [], []
    fig = plt.figure(figsize=(sizes['width_in'], sizes['height_in']))
    for i, (panel, letter) in enumerate(zip(panels, spec['panel_letters'])):
        draw_pathway(fig, (1-i)*pheight, pheight, letter, dataset,
                     panel, cfg, spec, patients, kw, pairs, displayed)
    layout_reviews.extend(dict(item, figure=spec['combined_name']) for item in displayed)
    save(fig, output, spec['combined_name'], cfg, records)
    for panel, letter in zip(panels, spec['panel_letters']):
        fig = plt.figure(figsize=(sizes['width_in'], pheight))
        single = []
        draw_pathway(fig, 0, pheight, letter, dataset, panel, cfg, spec, patients, kw, pairs, single)
        name = spec['single_prefix']+letter
        layout_reviews.extend(dict(item, figure=name) for item in single)
        save(fig, output, name, cfg, records)
    pd.DataFrame(displayed).to_csv(output/'displayed_pathway_panels.csv', index=False)
    kw.assign(display_epsilon_squared=kw.epsilon_squared.map(lambda v:f'{v:.3f}')).to_csv(output/'plotted_KW_effect_sizes.csv', index=False)
    pairs.assign(display_symbol=pairs.p_holm.map(stars), significant=pairs.p_holm.lt(cfg['annotations']['pairwise_alpha'])).to_csv(output/'pairwise_annotations.csv', index=False)
    patients.groupby(['dataset','cohort','subtype','group']).size().rename('n').reset_index().to_csv(output/'plotted_sample_sizes.csv', index=False)
    metadata = {'python':platform.python_version(), 'numpy':np.__version__, 'pandas':pd.__version__, 'matplotlib':matplotlib.__version__,
        'configuration_sha256':hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest(), 'source_analysis':spec['source_analysis'],
        'groups':spec['groups'], 'effect_size_formula':'rank epsilon-squared = H/(n-1)',
        'figures':records, 'annotation_layout_reviews':layout_reviews}
    (output/'render_metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    compose_figure4(output)
    print('Created Figure4.svg and separate pathway panels in', output)


import itertools
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests
from cycler import cycler


# Figure settings.
SETTINGS = {'figure': {'width_in': 7.0,
            'height_in': 6.8,
            'pathway_panel_height_in': 3.4,
            'dpi': 600,
            'preview_dpi': 180,
            'formats': ['svg', 'pdf', 'png']},
 'fonts': {'family': ['Arial', 'DejaVu Sans'],
           'base': 8.0,
           'axis_label': 9.0,
           'subtype': 8.0,
           'significance': 8.0,
           'cancer_title': 8.0,
           'panel_title': 9.0,
           'panel_letter': 12.0},
 'boxplot': {'width': 0.55,
             'whisker_IQR': 1.5,
             'fill_alpha': 0.55,
             'median_linewidth': 0.8,
             'edge_linewidth': 0.55,
             'show_points': True,
             'point_size': 2.0,
             'point_alpha': 0.22,
             'jitter': 0.13,
             'selected_hatch': {'G1': None, 'G2': None},
             'other_fill': '#D8DDE1',
             'other_points': '#969DA3',
             'point_color': '#555555'},
 'annotations': {'show_sample_sizes': True,
                 'subtype_rotation_degrees': 45,
                 'show_pairwise_brackets': True,
                 'show_ns': False,
                 'pairwise_alpha': 0.05,
                 'bracket_spacing': 0.11,
                 'bracket_linewidth': 0.45,
                 'KW_numeric_panels': ['TCGA:B', 'TCGA:C'],
                 'bracket_tip_pt': 2.5,
                 'label_gap_pt': 2.0,
                 'lane_gap_pt': 2.0,
                 'top_margin_pt': 4.0,
                 'data_gap_pt': 6.0,
                 'chart_extend_bottom_in': 0.12,
                 'minimum_data_fraction': 0.45},
 'group_colors': {'G1': '#0072B2', 'G2': '#D55E00'},
 'random_seed': 42,
 'cancers': [{'code': 'COAD',
              'tcga_label': 'COAD',
              'cptac_label': 'Colon cancer',
              'cptac_project': 'CPTAC-2',
              'color': '#0072B2',
              'subtypes': ['CMS1', 'CMS2', 'CMS3', 'CMS4'],
              'shared_label': 'COAD'},
             {'code': 'HNSC',
              'tcga_label': 'HNSC',
              'cptac_label': 'HNSCC',
              'cptac_project': 'CPTAC-3',
              'color': '#009E73',
              'subtypes': ['Atypical', 'Basal', 'Classical', 'Mesenchymal'],
              'shared_label': 'HNSC'},
             {'code': 'LUAD',
              'tcga_label': 'LUAD',
              'cptac_label': 'Lung adenocarcinoma',
              'cptac_project': 'CPTAC-3',
              'color': '#CC79A7',
              'subtypes': ['PI', 'PP', 'TRU'],
              'shared_label': 'LUAD'},
             {'code': 'STAD',
              'tcga_label': 'STAD',
              'cptac_label': 'Gastric cancer',
              'cptac_project': 'CPTAC-3',
              'color': '#607D8B',
              'subtypes': ['CIN', 'EBV', 'GS', 'MSI'],
              'shared_label': 'STAD'}]}

STYLE = {'axes.edgecolor': '#333333',
 'axes.facecolor': 'white',
 'axes.grid': True,
 'axes.labelpad': 4.0,
 'axes.labelsize': 9.0,
 'axes.labelweight': 'normal',
 'axes.linewidth': 0.8,
 'axes.prop_cycle': cycler('color', ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#F0E442', '#56B4E9', '#E69F00', '#000000']),
 'axes.spines.right': False,
 'axes.spines.top': False,
 'axes.titlesize': 10.0,
 'axes.titleweight': 'bold',
 'figure.autolayout': True,
 'figure.dpi': 300.0,
 'figure.edgecolor': 'white',
 'figure.facecolor': 'white',
 'figure.figsize': [3.5, 3.5],
 'font.family': ['sans-serif'],
 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
 'font.size': 9.0,
 'grid.alpha': 0.4,
 'grid.color': '#cccccc',
 'grid.linestyle': '-',
 'grid.linewidth': 0.5,
 'legend.borderpad': 0.3,
 'legend.fontsize': 8.0,
 'legend.frameon': False,
 'legend.handlelength': 1.5,
 'legend.loc': 'best',
 'lines.linewidth': 1.5,
 'lines.markeredgewidth': 0.5,
 'lines.markersize': 4.0,
 'savefig.bbox': 'tight',
 'savefig.dpi': 300.0,
 'savefig.format': 'pdf',
 'savefig.pad_inches': 0.05,
 'savefig.transparent': False,
 'scatter.edgecolors': 'face',
 'scatter.marker': 'o',
 'xtick.direction': 'out',
 'xtick.labelsize': 8.0,
 'xtick.major.size': 4.0,
 'xtick.major.width': 0.8,
 'xtick.minor.visible': False,
 'ytick.direction': 'out',
 'ytick.labelsize': 8.0,
 'ytick.major.size': 4.0,
 'ytick.major.width': 0.8,
 'ytick.minor.visible': False}

OUTPUT_DIR = Path(__file__).with_name("Figure_4_output")

ANALYSIS = {'dataset': 'TCGA',
 'groups': {'G1': ['COAD:CMS1', 'LUAD:PI', 'STAD:EBV', 'STAD:MSI'],
            'G2': ['HNSC:Classical', 'LUAD:PP', 'STAD:CIN']},
 'panels': [{'group_label': 'G1',
             'direction': 'higher',
             'pathway': 'REACTOME_TAK1_DEPENDENT_IKK_AND_NF_KAPPA_B_ACTIVATION',
             'label': 'TAK1-dependent IKK/NF-κB activation',
             'role': 'main'},
            {'group_label': 'G2',
             'direction': 'lower',
             'pathway': 'REACTOME_THE_NLRP3_INFLAMMASOME',
             'label': 'NLRP3 inflammasome',
             'role': 'main'}],
 'combined_name': 'Figure4BC',
 'single_prefix': 'Figure4',
 'panel_letters': ['B', 'C'],
 'source_analysis': 'Primary Xena Toil / GDC TPM analysis, 12 December 2026'}

def calculate_tests(patients, spec):
    kw_rows, pair_rows = [], []
    for panel in spec['panels']:
        name, pathway = panel['group_label'], panel['pathway']
        column = 'Full__' + pathway
        cancers = sorted({node.split(':')[0] for node in spec['groups'][name]})
        for cancer in cancers:
            d = patients[patients.cohort.eq(cancer)]
            levels = sorted(d.group.unique())
            h, p = kruskal(*[d.loc[d.group.eq(s), column] for s in levels])
            meta = dict(selected_group=name, pathway=pathway, dataset=spec['dataset'], cohort=cancer)
            kw_rows.append(dict(**meta, n=len(d), k=len(levels), H=h, p=p, epsilon_squared=h/(len(d)-1)))
            rows = []
            for a, b in itertools.combinations(levels, 2):
                x, y = d.loc[d.group.eq(a), column], d.loc[d.group.eq(b), column]
                p = mannwhitneyu(x, y, alternative='two-sided', method='asymptotic').pvalue
                rows.append(dict(**meta, group1=a, group2=b, s1=a.split(':')[1], s2=b.split(':')[1],
                                 delta_median=x.median()-y.median(), p=p))
            adjusted = multipletests([r['p'] for r in rows], method='holm')[1]
            for row, p in zip(rows, adjusted):
                row['p_holm'] = p
            pair_rows.extend(rows)
    return pd.DataFrame(kw_rows), pd.DataFrame(pair_rows)

# Original editable panel-A artwork.
PANEL_A_SVG = '<?xml version=\'1.0\' encoding=\'utf-8\'?>\n<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 2100 755" fill-rule="evenodd" clip-rule="evenodd" xml:space="preserve" overflow="hidden" width="504pt" height="181.2pt"><g id="figure_1"><g id="patch_1"><rect x="0" y="0" width="2100" height="2745" fill="#FFFFFF" fill-rule="nonzero"/></g><g id="axes_1"><g id="patch_2"><rect x="45" y="165" width="975" height="216" stroke="#666666" stroke-width="2.5" fill="#FFFFFF" fill-rule="nonzero"/></g><g id="patch_3"><rect x="1080" y="165" width="975" height="216" stroke="#666666" stroke-width="2.5" fill="#FFFFFF" fill-rule="nonzero"/></g><g id="patch_4"><path d="M1050 416.332 1050 444.857" stroke="#666666" stroke-width="2.5" stroke-linecap="round" fill="none" fill-rule="nonzero"/><path d="M1055 434.857 1050 444.857 1045 434.857 1055 434.857Z" stroke="#666666" stroke-width="2.5" stroke-linecap="round" fill="#666666" fill-rule="nonzero"/></g><g id="line2d_1"><path d="M532.5 381 532.5 408" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="line2d_2"><path d="M1567.5 381 1567.5 408" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="line2d_3"><path d="M532.5 408 1567.5 408" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="line2d_4"><path d="M45 534 2055 534" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="line2d_5"><path d="M45 607.5 2055 607.5" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="line2d_6"><path d="M45 681 2055 681" stroke="#666666" stroke-width="2.5" stroke-linecap="square" fill="none" fill-rule="nonzero"/></g><g id="text_1"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="716.504" y="119.471">19 molecular subtypes across 5 cancer types</text></g><g id="text_2"><text fill="#111111" font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="35.417" x="261.86" y="219.181">1. Relative CCTF-71 GS<tspan letter-spacing="-2.63">V</tspan><tspan letter-spacing="1.31">A </tspan>score</text></g><g id="text_3"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="262.01" y="291.049">Subtype vs pooled same-cancer rest</text><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="181.846" y="325.97">Same direction and BH q &lt; 0.10 in both cohorts</text></g><g id="text_4"><g transform="matrix(35.4167 0 0 35.4167 1768.23 219.164)"/><g transform="matrix(35.4167 0 0 35.4167 1780.03 219.164)"/><text fill="#111111" font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="35.417" x="1295.9" y="219.164">2. Similar CCTF-71 gene pro<tspan letter-spacing="-21.63">ﬁ</tspan><tspan x="1789.87" y="219.164">l</tspan>es</text></g><g id="text_5"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="1275.62" y="294.4">Every member pair : Spearman ρ ≥ 0.20</text><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="1458.18" y="328.854">in both cohorts</text></g><g id="text_6"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="33.333" x="485.767" y="491.625">Largest qualifying group in each direction spanning at least two cancer types</text></g><g id="text_7"><text fill="#111111" font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="35.417" x="66" y="579.914">G1 \xa0Higher-score</text></g><g id="text_8"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="35.417" x="531" y="579.914">Colon CMS1 \xa0· \xa0Lung PI \xa0· \xa0Gastric EBV \xa0· \xa0Gastric MSI</text></g><g id="text_9"><text fill="#111111" font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="35.417" x="66" y="653.431">G2 \xa0Lower-score</text></g><g id="text_10"><text fill="#111111" font-family="ArialMT,Arial,Arial" font-size="35.417" x="531" y="653.414">Head and neck Classical \xa0· \xa0Lung P<tspan letter-spacing="-0.64">P</tspan><tspan letter-spacing="0.64"> </tspan>\xa0· \xa0Gastric CIN</text></g></g><g id="text_91"><text font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="50" x="24" y="65.789">A</text></g><g id="text_92"><text fill="#111111" font-family="Arial-BoldMT,Arial,Arial" font-weight="700" font-size="41.667" x="102" y="65.824">Cross-cancer group selection</text></g></g></svg>'

def compose_figure4(output):
    from lxml import etree as E
    ns = 'http://www.w3.org/2000/svg'
    a = E.fromstring(PANEL_A_SVG.encode('utf-8'))
    bc = E.parse(str(output/'Figure4BC.svg')).getroot()
    for key, value in dict(x='0', y='0', width='504', height='181.2', overflow='hidden').items():
        a.set(key, value)
    for key, value in dict(x='0', y='181.2', width='504', height='489.6').items():
        bc.set(key, value)
    for node in a.iter():
        if 'id' in node.attrib:
            node.set('id', 'panelA_'+node.get('id'))
        for key, value in list(node.attrib.items()):
            if E.QName(key).localname == 'href' and value.startswith('#'):
                node.set(key, '#panelA_'+value[1:])
            elif 'url(#' in value:
                node.set(key, value.replace('url(#', 'url(#panelA_'))
    root = E.Element('{'+ns+'}svg', nsmap={None:ns})
    for key,value in dict(width='504pt', height='670.8pt', viewBox='0 0 504 670.8').items():
        root.set(key,value)
    root.append(a);root.append(bc)
    (output/'Figure4.svg').write_bytes(E.tostring(root, encoding='utf-8', xml_declaration=True))


if __name__ == "__main__":
    main()
