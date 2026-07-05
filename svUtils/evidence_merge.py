#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd


def to_int(value, default=0):
    try:
        if value == '' or pd.isna(value):
            return default
        return int(float(value))
    except Exception:
        return default


def to_float(value, default=0.0):
    try:
        if value == '' or pd.isna(value):
            return default
        return float(value)
    except Exception:
        return default


def make_gene_pair(row):
    gp = str(row.get('GENE_PAIR', ''))
    if gp:
        return gp
    g1 = str(row.get('GENE1', row.get('LEFT_GENE', '')))
    g2 = str(row.get('GENE2', row.get('RIGHT_GENE', '')))
    if g1 and g2:
        parts = sorted([g1.split(',')[0], g2.split(',')[0]])
        return '--'.join(parts)
    return ''


def breakpoint_key(row, window):
    try:
        b1 = int(int(row.get('POS1', 0)) / window)
    except Exception:
        b1 = str(row.get('POS1', ''))
    try:
        b2 = int(int(row.get('POS2', 0)) / window)
    except Exception:
        b2 = str(row.get('POS2', ''))
    c1 = str(row.get('CHROM1', ''))
    c2 = str(row.get('CHROM2', ''))
    svtype = str(row.get('SVTYPE', ''))
    if (c2, str(b2)) < (c1, str(b1)):
        c1, c2 = c2, c1
        b1, b2 = b2, b1
    return '%s|%s|%s|%s|%s|%s' % (row.get('SAMPLE_ID', ''), svtype, c1, b1, c2, b2)


def merge_key(row, window):
    gp = make_gene_pair(row)
    if gp and str(row.get('SVTYPE', '')) == 'BND':
        return str(row.get('SAMPLE_ID', '')) + '|BND|GENEPAIR|' + gp
    return breakpoint_key(row, window)

def caller_support_value(sub, caller):
    hit = sub[sub['CALLER'].astype(str).str.lower() == caller.lower()]
    if hit.shape[0] == 0:
        return 0
    return max([to_int(x) for x in hit.get('SUPPORT_READS', hit.get('TUMOR_SUPPORT_READS', pd.Series([0]))).tolist()])


def merge_sv_events(sv_df, distance=100):
    if sv_df is None or sv_df.shape[0] == 0:
        return pd.DataFrame()
    df = sv_df.copy().fillna('')
    df['MERGE_KEY'] = [merge_key(row, distance) for _, row in df.iterrows()]

    rows = []
    for key, sub in df.groupby('MERGE_KEY', sort=False):
        sub = sub.copy()
        sub['__support'] = [to_int(x) for x in sub.get('SUPPORT_READS', sub.get('TUMOR_SUPPORT_READS', pd.Series([0]))).tolist()]
        sub['__qual'] = [to_float(x) for x in sub.get('QUAL', pd.Series([0])).tolist()]
        sub = sub.sort_values(['__support', '__qual'], ascending=False)
        primary = sub.iloc[0].to_dict()
        callers = sorted(set([str(x) for x in sub['CALLER'].tolist() if str(x) != '']))

        primary['CALLER_LIST'] = ','.join(callers)
        primary['CALLER_COUNT'] = len(callers)
        primary['CALLER_SUPPORT'] = len(callers)
        primary['PRIMARY_CALLER'] = primary.get('CALLER', '')
        primary['TOTAL_SUPPORT_READS'] = sum([to_int(x) for x in sub.get('SUPPORT_READS', sub.get('TUMOR_SUPPORT_READS', pd.Series([0]))).tolist()])
        primary['MAX_SUPPORT_READS'] = max([to_int(x) for x in sub.get('SUPPORT_READS', sub.get('TUMOR_SUPPORT_READS', pd.Series([0]))).tolist()])
        primary['MAX_QUAL'] = max([to_float(x) for x in sub.get('QUAL', pd.Series([0])).tolist()])
        primary['MANTA_SUPPORT'] = caller_support_value(sub, 'Manta')
        primary['DELLY_SUPPORT'] = caller_support_value(sub, 'Delly')
        primary['GRIDSS_SUPPORT'] = caller_support_value(sub, 'Gridss')
        primary['MERGED_RECORD_COUNT'] = sub.shape[0]
        primary['MERGE_KEY'] = key

        if len(callers) >= 2:
            if '|GENEPAIR|' in key:
                primary['CALLER_AGREEMENT'] = 'MULTI_CALLER_GENE_PAIR_MATCH'
            else:
                primary['CALLER_AGREEMENT'] = 'MULTI_CALLER_BREAKPOINT_MATCH'
        else:
            primary['CALLER_AGREEMENT'] = 'SINGLE_CALLER'

        normal_support = 0
        if 'NORMAL_SUPPORT_READS' in sub.columns:
            normal_support = max([to_int(x) for x in sub['NORMAL_SUPPORT_READS'].tolist()])
        primary['NORMAL_SUPPORT_READS'] = normal_support
        if normal_support >= 3:
            primary['NORMAL_SUPPORT_FLAG'] = 'FILTERED_NORMAL_SUPPORT'
        elif normal_support > 0:
            primary['NORMAL_SUPPORT_FLAG'] = 'REVIEW_NORMAL_BACKGROUND'
        else:
            primary['NORMAL_SUPPORT_FLAG'] = primary.get('NORMAL_SUPPORT_FLAG', 'NO_NORMAL_EVIDENCE')
        rows.append(primary)

    out = pd.DataFrame(rows)
    drop_cols = [c for c in out.columns if c.startswith('__')]
    if drop_cols:
        out = out.drop(columns=drop_cols)
    return out
