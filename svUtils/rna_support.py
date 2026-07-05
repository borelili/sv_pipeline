#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd


def normalize_gene(value):
    value = str(value).strip()
    if value == '' or value.upper() == 'NA':
        return ''
    return value.split('|')[0].split('.')[0]


def normalize_pair(g1, g2):
    g1 = normalize_gene(g1)
    g2 = normalize_gene(g2)
    if g1 == '' or g2 == '':
        return ''
    return '--'.join(sorted([g1, g2]))


def pair_from_row(row):
    if str(row.get('GENE_PAIR', '')):
        gp = str(row.get('GENE_PAIR', ''))
        parts = gp.replace('::', '--').replace('__', '--').split('--')
        if len(parts) == 2:
            return normalize_pair(parts[0], parts[1])
        return gp
    return normalize_pair(row.get('GENE1', row.get('LEFT_GENE', '')), row.get('GENE2', row.get('RIGHT_GENE', '')))


def read_fusion_file(path):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame()
    df = pd.read_csv(path, sep='\t', dtype=str).fillna('')
    lower = {c.lower(): c for c in df.columns}
    rows = []
    for _, r in df.iterrows():
        fusion_name = r.get(lower.get('fusion_name', ''), '') if 'fusion_name' in lower else ''
        left = r.get(lower.get('left_gene', ''), '') if 'left_gene' in lower else ''
        right = r.get(lower.get('right_gene', ''), '') if 'right_gene' in lower else ''
        if left == '' or right == '':
            for sep in ['--', '::', '-']:
                if sep in fusion_name:
                    parts = fusion_name.split(sep)
                    if len(parts) >= 2:
                        left, right = parts[0], parts[1]
                        break
        pair = normalize_pair(left, right)
        try:
            jr = int(float(r.get(lower.get('junction_reads', ''), r.get(lower.get('junction_read_count', ''), 0))))
        except Exception:
            jr = 0
        caller_support = r.get(lower.get('caller_support', ''), r.get(lower.get('caller', ''), ''))
        if pair:
            rows.append({'RNA_GENE_PAIR': pair, 'RNA_FUSION_NAME': fusion_name, 'RNA_JUNCTION_READS': jr, 'RNA_CALLER_SUPPORT': caller_support})
    return pd.DataFrame(rows)


def build_sample_fusion_map(samples):
    mapping = {}
    if samples is None or samples.shape[0] == 0 or 'rna_fusion_file' not in samples.columns:
        return mapping
    for _, row in samples.iterrows():
        sample_id = str(row.get('sample_id', ''))
        path = str(row.get('rna_fusion_file', ''))
        if path != '' and os.path.exists(path):
            mapping[sample_id] = read_fusion_file(path)
    return mapping


def add_rna_support(sv_df, sample_fusion_map):
    df = sv_df.copy().fillna('')
    support = []
    fusion_name = []
    junction_reads = []
    caller_support = []
    for _, row in df.iterrows():
        sample_id = str(row.get('SAMPLE_ID', ''))
        pair = pair_from_row(row)
        rna_df = sample_fusion_map.get(sample_id, pd.DataFrame())
        hit = pd.DataFrame()
        if rna_df.shape[0] > 0 and pair:
            hit = rna_df[rna_df['RNA_GENE_PAIR'] == pair]
        if hit.shape[0] > 0:
            best = hit.sort_values('RNA_JUNCTION_READS', ascending=False).iloc[0]
            support.append('YES')
            fusion_name.append(best.get('RNA_FUSION_NAME', ''))
            junction_reads.append(best.get('RNA_JUNCTION_READS', 0))
            caller_support.append(best.get('RNA_CALLER_SUPPORT', ''))
        else:
            support.append('NO')
            fusion_name.append('')
            junction_reads.append(0)
            caller_support.append('')
    df['RNA_SUPPORT'] = support
    df['RNA_FUSION_NAME'] = fusion_name
    df['RNA_JUNCTION_READS'] = junction_reads
    df['RNA_CALLER_SUPPORT'] = caller_support
    if 'FUNCTIONAL_FUSION_STATUS' in df.columns:
        df['FUNCTIONAL_FUSION_STATUS'] = ['RNA_SUPPORTED' if x == 'YES' else str(y) for x, y in zip(df['RNA_SUPPORT'], df['FUNCTIONAL_FUSION_STATUS'])]
    else:
        df['FUNCTIONAL_FUSION_STATUS'] = ['RNA_SUPPORTED' if x == 'YES' else 'UNKNOWN' for x in df['RNA_SUPPORT']]
    return df
