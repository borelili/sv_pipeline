#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd


def to_float(value, default=None):
    try:
        if value == '' or pd.isna(value):
            return default
        return float(value)
    except Exception:
        return default


def evaluate_one(row, min_mean_depth=100, min_mapped_pct=90, max_duplicate_pct=80, min_pct_100x=50):
    reasons = []
    status = 'PASS'

    mapped = to_float(row.get('mapped_pct', ''))
    if mapped is not None and mapped < min_mapped_pct:
        status = 'FAIL'
        reasons.append('mapped_pct_below_%s' % min_mapped_pct)

    mean_depth = to_float(row.get('mean_depth', ''))
    if mean_depth is not None:
        if mean_depth < min_mean_depth * 0.5:
            status = 'FAIL'
            reasons.append('mean_depth_below_hard_threshold')
        elif mean_depth < min_mean_depth and status != 'FAIL':
            status = 'WARN'
            reasons.append('mean_depth_below_%s' % min_mean_depth)

    duplicate = to_float(row.get('duplicate_pct', ''))
    if duplicate is not None and duplicate > max_duplicate_pct:
        if status != 'FAIL':
            status = 'WARN'
        reasons.append('duplicate_pct_above_%s' % max_duplicate_pct)

    pct100 = to_float(row.get('pct_100x', ''))
    if pct100 is not None and pct100 < min_pct_100x:
        if status != 'FAIL':
            status = 'WARN'
        reasons.append('pct_100x_below_%s' % min_pct_100x)

    if len(reasons) == 0:
        reasons.append('QC_PASS')
    return status, ';'.join(reasons)


def build_qc_status_table(bam_qc_df, min_mean_depth=100, min_mapped_pct=90, max_duplicate_pct=80, min_pct_100x=50):
    if bam_qc_df is None or bam_qc_df.shape[0] == 0:
        return pd.DataFrame(columns=['SAMPLE_ID', 'QC_STATUS', 'QC_REASON'])
    rows = []
    for sample_id, sub in bam_qc_df.groupby('sample_id'):
        sample_status = 'PASS' 
        sample_reasons = []
        for _, row in sub.iterrows():
            role = str(row.get('bam_role', 'sample'))
            status, reason = evaluate_one(row, min_mean_depth, min_mapped_pct, max_duplicate_pct, min_pct_100x)
            if status == 'FAIL':
                sample_status = 'FAIL'
            elif status == 'WARN' and sample_status != 'FAIL':
                sample_status = 'WARN'
            sample_reasons.append('%s:%s' % (role, reason))
        rows.append({'SAMPLE_ID': sample_id, 'QC_STATUS': sample_status, 'QC_REASON': '|'.join(sample_reasons)})
    return pd.DataFrame(rows)