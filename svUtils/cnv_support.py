#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd


def parse_cnvkit_table(cnv_table, sample_id):
    if cnv_table is None or cnv_table == '' or not os.path.exists(cnv_table):
        return pd.DataFrame()
    df = pd.read_csv(cnv_table, sep='\t').fillna('')
    rows = []
    for _, r in df.iterrows():
        chrom = r.get('chromosome', r.get('chrom', ''))
        start = int(float(r.get('start', 0))) + 1
        end = int(float(r.get('end', start)))
        gene = str(r.get('gene', ''))
        log2 = r.get('log2', '')
        cn = r.get('cn', '')
        cnv_type = 'NEUTRAL'
        try:
            if float(log2) < -0.4:
                cnv_type = 'DEL'
            elif float(log2) > 0.4:
                cnv_type = 'DUP'
        except Exception:
            pass
        if cnv_type == 'NEUTRAL':
            continue
        rows.append({
            'SAMPLE_ID': sample_id,
            'CNV_CHROM': chrom,
            'CNV_START': start,
            'CNV_END': end,
            'CNV_GENE': gene,
            'CNV_TYPE': cnv_type,
            'CNV_LOG2_RATIO': log2,
            'CNV_COPY_NUMBER': cn,
            'CNV_REGION': '%s:%s-%s' % (chrom, start, end)
        })
    return pd.DataFrame(rows)


def overlap(a_start, a_end, b_start, b_end):
    try:
        a_start = int(a_start); a_end = int(a_end); b_start = int(b_start); b_end = int(b_end)
    except Exception:
        return False
    if a_end < a_start:
        a_start, a_end = a_end, a_start
    if b_end < b_start:
        b_start, b_end = b_end, b_start
    return a_start <= b_end and b_start <= a_end


def genes_from_row(row):
    genes = []
    for col in ['GENE1', 'GENE2', 'GENES_OVERLAPPED', 'LEFT_GENE', 'RIGHT_GENE']:
        value = str(row.get(col, ''))
        if value:
            genes.extend([x for x in value.split(',') if x])
    return set(genes)


def add_cnv_support(sv_df, cnv_df):
    df = sv_df.copy().fillna('')
    if cnv_df is None or cnv_df.shape[0] == 0:
        df['CNV_SUPPORT'] = 'NO'
        df['CNV_TYPE'] = ''
        df['CNV_LOG2_RATIO'] = ''
        df['CNV_COPY_NUMBER'] = ''
        df['CNV_REGION'] = ''
        return df
    cnv_df = cnv_df.copy().fillna('')
    support = []
    cnv_type = []
    log2 = []
    cn = []
    region = []
    for _, row in df.iterrows():
        sample_id = str(row.get('SAMPLE_ID', ''))
        svtype = str(row.get('SVTYPE', ''))
        hit = cnv_df[cnv_df['SAMPLE_ID'].astype(str) == sample_id]
        if svtype in ['DEL', 'DUP']:
            hit = hit[hit['CNV_TYPE'].astype(str) == svtype]
        genes = genes_from_row(row)
        selected = pd.DataFrame()
        if len(genes) > 0 and 'CNV_GENE' in hit.columns:
            selected = hit[hit['CNV_GENE'].astype(str).apply(lambda x: len(set([g for g in x.split(',') if g]).intersection(genes)) > 0)]
        if selected.shape[0] == 0:
            chrom = str(row.get('CHROM1', ''))
            selected = hit[(hit['CNV_CHROM'].astype(str) == chrom) & hit.apply(lambda r: overlap(row.get('POS1', 0), row.get('POS2', 0), r.get('CNV_START', 0), r.get('CNV_END', 0)), axis=1)]
        if selected.shape[0] > 0:
            best = selected.iloc[0]
            support.append('YES')
            cnv_type.append(best.get('CNV_TYPE', ''))
            log2.append(best.get('CNV_LOG2_RATIO', ''))
            cn.append(best.get('CNV_COPY_NUMBER', ''))
            region.append(best.get('CNV_REGION', ''))
        else:
            support.append('NO')
            cnv_type.append('')
            log2.append('')
            cn.append('')
            region.append('')
    df['CNV_SUPPORT'] = support
    df['CNV_TYPE'] = cnv_type
    df['CNV_LOG2_RATIO'] = log2
    df['CNV_COPY_NUMBER'] = cn
    df['CNV_REGION'] = region
    return df
