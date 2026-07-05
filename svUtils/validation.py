#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd


def norm(value):
    return str(value).strip()


def to_int(value, default=0):
    try:
        if value == '' or pd.isna(value):
            return default
        return int(float(value))
    except Exception:
        return default


def to_float(value, default=None):
    try:
        if value == '' or pd.isna(value):
            return default
        return float(value)
    except Exception:
        return default


def normalize_pair(g1, g2):
    g1 = norm(g1).split(',')[0]
    g2 = norm(g2).split(',')[0]
    if g1 == '' or g2 == '':
        return g1 or g2
    return '--'.join(sorted([g1, g2]))


def truth_pair(row):
    if 'truth_gene_pair' in row and norm(row.get('truth_gene_pair', '')):
        return norm(row.get('truth_gene_pair', ''))
    if 'gene_pair' in row and norm(row.get('gene_pair', '')):
        return norm(row.get('gene_pair', ''))
    return normalize_pair(row.get('truth_gene1', row.get('gene1', '')), row.get('truth_gene2', row.get('gene2', '')))


def pred_pair(row):
    if norm(row.get('GENE_PAIR', '')):
        return norm(row.get('GENE_PAIR', ''))
    return normalize_pair(row.get('LEFT_GENE', row.get('GENE1', '')), row.get('RIGHT_GENE', row.get('GENE2', '')))


def breakpoint_match(t, p, window):
    if norm(t.get('truth_chrom1', t.get('chrom1', ''))) == '' or norm(p.get('CHROM1', '')) == '':
        return False
    tc1 = norm(t.get('truth_chrom1', t.get('chrom1', '')))
    tc2 = norm(t.get('truth_chrom2', t.get('chrom2', '')))
    pc1 = norm(p.get('CHROM1', ''))
    pc2 = norm(p.get('CHROM2', ''))
    tp1 = to_int(t.get('truth_pos1', t.get('pos1', 0)))
    tp2 = to_int(t.get('truth_pos2', t.get('pos2', 0)))
    pp1 = to_int(p.get('POS1', 0))
    pp2 = to_int(p.get('POS2', 0))
    direct = tc1 == pc1 and tc2 == pc2 and abs(tp1 - pp1) <= window and abs(tp2 - pp2) <= window
    swapped = tc1 == pc2 and tc2 == pc1 and abs(tp1 - pp2) <= window and abs(tp2 - pp1) <= window
    return direct or swapped


def event_match(t, p):
    te = norm(t.get('truth_event_name', t.get('event_name', '')))
    pe = norm(p.get('EVENT_NAME', ''))
    return te != '' and pe != '' and te == pe


def gene_pair_match(t, p):
    tp = truth_pair(t)
    pp = pred_pair(p)
    return tp != '' and pp != '' and tp == pp


def is_predicted_positive(row, mode):
    status = norm(row.get('REPORT_STATUS', ''))
    if mode == 'reportable':
        return status == 'REPORTABLE'
    return status in ['REPORTABLE', 'REVIEW', 'LOW_CONFIDENCE']


def find_match(truth_row, pred_df, mode, window):
    sample_id = norm(truth_row.get('sample_id', truth_row.get('SAMPLE_ID', '')))
    sub = pred_df[pred_df['SAMPLE_ID'].astype(str) == sample_id]
    sub = sub[sub.apply(lambda r: is_predicted_positive(r, mode), axis=1)]
    if sub.shape[0] == 0:
        return None, 'NO_MATCH'
    for _, p in sub.iterrows():
        if event_match(truth_row, p):
            return p, 'EVENT_LEVEL'
    for _, p in sub.iterrows():
        if gene_pair_match(truth_row, p):
            return p, 'GENE_PAIR_LEVEL'
    for _, p in sub.iterrows():
        if breakpoint_match(truth_row, p, window):
            return p, 'BREAKPOINT_LEVEL'
    return None, 'NO_MATCH'


def metrics_from_counts(tp, fp, fn, tn):
    sensitivity = tp / (tp + fn) if tp + fn > 0 else ''
    specificity = tn / (tn + fp) if tn + fp > 0 else ''
    precision = tp / (tp + fp) if tp + fp > 0 else ''
    recall = sensitivity
    f1 = 2 * precision * recall / (precision + recall) if precision != '' and recall != '' and precision + recall > 0 else ''
    return {
        'TP': tp, 'FP': fp, 'FN': fn, 'TN': tn,
        'sensitivity_PPA': sensitivity,
        'specificity_NPA': specificity,
        'precision_PPV': precision,
        'recall': recall,
        'F1': f1
    }


def validation_counts(sub):
    tp = (sub['validation_result'] == 'TP').sum()
    fp = (sub['validation_result'] == 'FP').sum()
    fn = (sub['validation_result'] == 'FN').sum()
    tn = (sub['validation_result'] == 'TN').sum()
    return metrics_from_counts(tp, fp, fn, tn)


def size_bin_from_values(svlen, svtype=''):
    if str(svtype).upper() == 'BND':
        return 'BND_OR_TRA'
    size = abs(to_int(svlen, 0))
    if size == 0:
        return 'UNKNOWN_SIZE'
    if size < 500:
        return '50_500bp'
    if size < 10000:
        return '500bp_10kb'
    if size < 1000000:
        return '10kb_1Mb'
    return 'gt_1Mb'


def purity_bin(value):
    v = to_float(value)
    if v is None:
        return 'UNKNOWN'
    if v < 0.1:
        return 'lt_10pct'
    if v < 0.2:
        return '10_20pct'
    if v < 0.5:
        return '20_50pct'
    return 'gte_50pct'


def validate_mode(truth_df, pred_df, mode, window):
    detail = []
    matched_pred_idx = set()
    tp = fp = fn = tn = 0

    for idx, t in truth_df.iterrows():
        truth_status = norm(t.get('truth_status', t.get('status', 'POSITIVE'))).upper()
        positive_truth = truth_status not in ['NEGATIVE', 'WT', 'ABSENT', 'NO', 'FALSE']
        match, match_level = find_match(t, pred_df, mode, window)
        sample_id = norm(t.get('sample_id', t.get('SAMPLE_ID', '')))
        if positive_truth:
            if match is not None:
                tp += 1
                matched_pred_idx.add(match.name)
                result = 'TP'
            else:
                fn += 1
                result = 'FN'
        else:
            if match is not None:
                fp += 1
                matched_pred_idx.add(match.name)
                result = 'FP'
            else:
                tn += 1
                result = 'TN'
        detail.append({
            'mode': mode,
            'sample_id': sample_id,
            'truth_event_name': t.get('truth_event_name', t.get('event_name', '')),
            'truth_svtype': t.get('truth_svtype', t.get('svtype', '')),
            'truth_gene_pair': truth_pair(t),
            'truth_status': truth_status,
            'truth_method': t.get('truth_method', ''),
            'sample_type': t.get('sample_type', ''),
            'tumor_purity': t.get('tumor_purity', ''),
            'tumor_purity_bin': purity_bin(t.get('tumor_purity', '')),
            'truth_svlen': t.get('truth_svlen', t.get('svlen', '')),
            'size_bin': size_bin_from_values(t.get('truth_svlen', t.get('svlen', '')), t.get('truth_svtype', t.get('svtype', ''))),
            'dilution_level': t.get('dilution_level', ''),
            'truth_vaf': t.get('truth_vaf', ''),
            'replicate_group': t.get('replicate_group', ''),
            'replicate_id': t.get('replicate_id', ''),
            'batch': t.get('batch', ''),
            'match_level': match_level,
            'pred_report_status': '' if match is None else match.get('REPORT_STATUS', ''),
            'pred_caller_count': '' if match is None else match.get('CALLER_COUNT', ''),
            'pred_detectability': '' if match is None else match.get('SV_DETECTABILITY', ''),
            'validation_result': result
        })

    for idx, p in pred_df.iterrows():
        if idx in matched_pred_idx:
            continue
        if is_predicted_positive(p, mode):
            fp += 1
            detail.append({
                'mode': mode,
                'sample_id': p.get('SAMPLE_ID', ''),
                'truth_event_name': '',
                'truth_svtype': p.get('SVTYPE', ''),
                'truth_gene_pair': pred_pair(p),
                'truth_status': 'NO_TRUTH_MATCH',
                'truth_method': '',
                'sample_type': p.get('SAMPLE_TYPE', ''),
                'tumor_purity': p.get('TUMOR_PURITY', ''),
                'tumor_purity_bin': purity_bin(p.get('TUMOR_PURITY', '')),
                'truth_svlen': p.get('SVLEN', ''),
                'size_bin': size_bin_from_values(p.get('SVLEN', ''), p.get('SVTYPE', '')),
                'dilution_level': '',
                'truth_vaf': '',
                'replicate_group': '',
                'replicate_id': '',
                'batch': '',
                'match_level': 'NO_TRUTH_MATCH',
                'pred_report_status': p.get('REPORT_STATUS', ''),
                'pred_caller_count': p.get('CALLER_COUNT', ''),
                'pred_detectability': p.get('SV_DETECTABILITY', ''),
                'validation_result': 'FP'
            })

    summary = metrics_from_counts(tp, fp, fn, tn)
    summary['mode'] = mode
    return pd.DataFrame(detail), summary


def write_group_metrics(detail_df, outdir):
    group_cols = ['truth_svtype', 'size_bin', 'sample_type', 'tumor_purity_bin', 'truth_method', 'batch', 'match_level', 'pred_caller_count', 'pred_detectability']
    rows = []
    for mode, sub_mode in detail_df.groupby('mode'):
        for col in group_cols:
            if col not in sub_mode.columns:
                continue
            for value, sub in sub_mode.groupby(col, dropna=False):
                row = validation_counts(sub)
                row['mode'] = mode
                row['group_by'] = col
                row['group_value'] = value
                rows.append(row)
    group_df = pd.DataFrame(rows)
    group_df.to_csv(os.path.join(outdir, 'validation_by_group.tsv'), sep='\t', index=False)
    if group_df.shape[0] > 0:
        by_svtype = group_df[group_df['group_by'] == 'truth_svtype']
        by_svtype.to_csv(os.path.join(outdir, 'validation_by_svtype.tsv'), sep='\t', index=False)
    else:
        pd.DataFrame().to_csv(os.path.join(outdir, 'validation_by_svtype.tsv'), sep='\t', index=False)


def write_lod_metrics(detail_df, outdir):
    rows = []
    cols = ['dilution_level', 'truth_vaf', 'tumor_purity_bin']
    pos = detail_df[~detail_df['truth_status'].isin(['NEGATIVE', 'WT', 'ABSENT', 'NO', 'FALSE', 'NO_TRUTH_MATCH'])]
    for mode, sub_mode in pos.groupby('mode'):
        for col in cols:
            if col not in sub_mode.columns:
                continue
            for value, sub in sub_mode.groupby(col, dropna=False):
                if value == '':
                    continue
                detected = (sub['validation_result'] == 'TP').sum()
                total = sub.shape[0]
                rows.append({
                    'mode': mode,
                    'level_by': col,
                    'level_value': value,
                    'truth_positive_samples': total,
                    'detected': detected,
                    'detection_rate': detected / total if total > 0 else '',
                    'meets_95pct': 'YES' if total > 0 and detected / total >= 0.95 else 'NO'
                })
    pd.DataFrame(rows).to_csv(os.path.join(outdir, 'validation_lod.tsv'), sep='\t', index=False)


def write_repeatability(detail_df, outdir):
    rows = []
    if 'replicate_group' not in detail_df.columns:
        pd.DataFrame().to_csv(os.path.join(outdir, 'validation_repeatability_reproducibility.tsv'), sep='\t', index=False)
        return
    sub = detail_df[detail_df['replicate_group'].astype(str) != '']
    for (mode, group), g in sub.groupby(['mode', 'replicate_group']):
        batches = sorted(set([str(x) for x in g.get('batch', pd.Series([])).tolist() if str(x) != '']))
        calls = sorted(set(g['validation_result'].astype(str).tolist()))
        rows.append({
            'mode': mode,
            'replicate_group': group,
            'replicate_count': g.shape[0],
            'batches': ','.join(batches),
            'batch_count': len(batches),
            'results': ','.join(calls),
            'repeatability_consistent': 'YES' if len(calls) == 1 and len(batches) <= 1 else 'NO',
            'reproducibility_consistent': 'YES' if len(calls) == 1 and len(batches) > 1 else 'NO' if len(batches) > 1 else 'NOT_EVALUATED'
        })
    pd.DataFrame(rows).to_csv(os.path.join(outdir, 'validation_repeatability_reproducibility.tsv'), sep='\t', index=False)


def run_validation(truth_sv, final_sv, outdir, breakpoint_window=500):
    if truth_sv is None or truth_sv == '' or not os.path.exists(truth_sv):
        return None
    truth_df = pd.read_csv(truth_sv, sep='\t', dtype=str).fillna('')
    pred_df = pd.read_csv(final_sv, sep='\t', dtype=str).fillna('')
    os.makedirs(outdir, exist_ok=True)

    details = []
    summaries = []
    for mode in ['reportable', 'candidate']:
        detail, summary = validate_mode(truth_df, pred_df, mode, breakpoint_window)
        details.append(detail)
        summaries.append(summary)

    detail_df = pd.concat(details, ignore_index=True) if details else pd.DataFrame()
    summary_df = pd.DataFrame(summaries)
    detail_df.to_csv(os.path.join(outdir, 'validation_detail.tsv'), sep='\t', index=False)
    summary_df.to_csv(os.path.join(outdir, 'validation_summary.tsv'), sep='\t', index=False)

    write_group_metrics(detail_df, outdir)
    write_lod_metrics(detail_df, outdir)
    write_repeatability(detail_df, outdir)
    return summary_df
