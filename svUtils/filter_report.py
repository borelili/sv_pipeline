#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd


def to_number(x, default=0):
    try:
        if x == '' or pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def to_int(x, default=0):
    try:
        if x == '' or pd.isna(x):
            return default
        return int(float(x))
    except Exception:
        return default


def get_qc_maps(qc_status_df):
    status_map = {}
    reason_map = {}
    if qc_status_df is None or qc_status_df.shape[0] == 0:
        return status_map, reason_map
    for _, row in qc_status_df.iterrows():
        sid = str(row.get('SAMPLE_ID', row.get('sample_id', '')))
        status_map[sid] = str(row.get('QC_STATUS', 'PASS'))
        reason_map[sid] = str(row.get('QC_REASON', ''))
    return status_map, reason_map


def sufficient_evidence(row, min_sr, min_pr):
    sr = to_int(row.get('SPLIT_READS', row.get('TUMOR_SPLIT_READS', 0)))
    pr = to_int(row.get('PAIRED_READS', row.get('TUMOR_PAIRED_READS', 0)))
    total = to_int(row.get('TOTAL_SUPPORT_READS', row.get('SUPPORT_READS', 0)))
    caller_count = to_int(row.get('CALLER_COUNT', row.get('CALLER_SUPPORT', 1)), 1)
    cnv_support = str(row.get('CNV_SUPPORT', 'NO')) == 'YES'
    if sr >= min_sr and pr >= min_pr:
        return True
    if sr >= min_sr and caller_count >= 2:
        return True
    if total >= (min_sr + min_pr) and caller_count >= 2:
        return True
    if str(row.get('SVTYPE', '')) in ['DEL', 'DUP'] and cnv_support and (sr >= 1 or pr >= 2 or total >= 3):
        return True
    return False


def evidence_level(row, min_sr, min_pr):
    sr = to_int(row.get('SPLIT_READS', row.get('TUMOR_SPLIT_READS', 0)))
    pr = to_int(row.get('PAIRED_READS', row.get('TUMOR_PAIRED_READS', 0)))
    total = to_int(row.get('TOTAL_SUPPORT_READS', row.get('SUPPORT_READS', 0)))
    caller_count = to_int(row.get('CALLER_COUNT', row.get('CALLER_SUPPORT', 1)), 1)
    qual = to_number(row.get('QUAL', row.get('MAX_QUAL', 0)))
    cnv_support = str(row.get('CNV_SUPPORT', 'NO')) == 'YES'
    rna_support = str(row.get('RNA_SUPPORT', 'NO')) == 'YES'

    if rna_support and caller_count >= 1 and (sr >= min_sr or pr >= min_pr):
        return 'HIGH'
    if caller_count >= 2 and (sr >= min_sr or pr >= min_pr or total >= min_sr + min_pr):
        return 'HIGH'
    if str(row.get('SVTYPE', '')) in ['DEL', 'DUP'] and cnv_support and (sr >= 1 or pr >= 2 or total >= 3):
        return 'HIGH'
    if qual >= 50 and (sr >= min_sr or pr >= min_pr):
        return 'HIGH'
    if sr >= min_sr or pr >= min_pr or total >= min_sr + min_pr:
        return 'MEDIUM'
    if sr >= 1 or pr >= 2 or total >= 2:
        return 'LOW'
    return 'VERY_LOW'


def has_clinical_relevance(row):
    if str(row.get('KNOWN_EVENT', 'NO')) == 'YES':
        return True
    if str(row.get('ACTIONABLE', 'NO')) == 'YES':
        return True
    if str(row.get('CANCER_GENE_HIT', '')) != '':
        return True
    if str(row.get('TARGET_GENE_HIT', '')) != '':
        return True
    return False


def filter_and_report_sv(sv_df, min_qual, min_sr, min_pr, min_svlen, target_only=False, keep_imprecise=False, qc_status_df=None):
    df = sv_df.copy().fillna('')
    qc_status_map, qc_reason_map = get_qc_maps(qc_status_df)

    report_status = []
    evidence_levels = []
    confidence = []
    review_reasons = []

    for _, row in df.iterrows():
        reasons = []
        status = ''
        sid = str(row.get('SAMPLE_ID', ''))
        qc_status = qc_status_map.get(sid, str(row.get('QC_STATUS', 'PASS')) or 'PASS')
        qc_reason = qc_reason_map.get(sid, str(row.get('QC_REASON', '')))
        svtype = str(row.get('SVTYPE', ''))
        qual = to_number(row.get('QUAL', row.get('MAX_QUAL', 0)))
        svlen = row.get('SVLEN', '')
        normal_flag = str(row.get('NORMAL_SUPPORT_FLAG', ''))
        artifact_reason = str(row.get('ARTIFACT_REASON', ''))
        pon_hit = str(row.get('PON_HIT', 'NO'))
        blacklist_hit = str(row.get('BLACKLIST_HIT', 'NO'))
        lowmap = str(row.get('LOW_MAPPABILITY_FLAG', 'NO'))
        segdup = str(row.get('SEGDUP_FLAG', 'NO'))
        in_target = str(row.get('IN_TARGET_REGION', ''))
        detectability = str(row.get('SV_DETECTABILITY', ''))
        cancer_type_match = str(row.get('CANCER_TYPE_MATCH', ''))
        functional_status = str(row.get('FUNCTIONAL_FUSION_STATUS', ''))
        kinase_retained = str(row.get('KINASE_DOMAIN_RETAINED', ''))
        frame_status = str(row.get('FRAME_STATUS', ''))
        precise = str(row.get('PRECISE', ''))
        rna_support = str(row.get('RNA_SUPPORT', 'NO'))
        cnv_support = str(row.get('CNV_SUPPORT', 'NO'))
        known = str(row.get('KNOWN_EVENT', 'NO')) == 'YES'
        actionable = str(row.get('ACTIONABLE', 'NO')) == 'YES'
        relevant = has_clinical_relevance(row)
        evidence = evidence_level(row, min_sr, min_pr)
        enough = sufficient_evidence(row, min_sr, min_pr)

        try:
            if svtype in ['DEL', 'DUP', 'INV', 'INS'] and abs(int(float(svlen))) < min_svlen:
                status = 'FILTERED'
                reasons.append('SV length below threshold')
        except Exception:
            pass

        if status == '' and qc_status == 'FAIL':
            status = 'QC_FAILED'
            reasons.append('sample QC failed: %s' % qc_reason)

        if status == '' and normal_flag == 'FILTERED_NORMAL_SUPPORT':
            status = 'FILTERED'
            reasons.append('matched normal has SV support')

        if status == '' and pon_hit == 'YES':
            status = 'FILTERED'
            reasons.append('PON recurrent artifact')

        if status == '' and blacklist_hit == 'YES':
            status = 'FILTERED'
            reasons.append('breakpoint overlaps blacklist')

        if status == '' and qual < min_qual and svtype not in ['CNV']:
            if known or actionable:
                status = 'REVIEW'
                reasons.append('known/actionable event but QUAL below threshold')
            else:
                status = 'LOW_CONFIDENCE'
                reasons.append('QUAL below threshold')

        if status == '' and not enough:
            status = 'LOW_CONFIDENCE'
            reasons.append('low split/pair/caller support')

        if status == '' and precise != 'True' and not keep_imprecise and svtype not in ['CNV']:
            if evidence in ['HIGH', 'MEDIUM']:
                reasons.append('imprecise breakpoint retained due to evidence')
            else:
                status = 'LOW_CONFIDENCE'
                reasons.append('imprecise breakpoint with weak support')

        if status == '' and target_only:
            if in_target != 'YES' and str(row.get('CANCER_GENE_HIT', '')) == '' and str(row.get('TARGET_GENE_HIT', '')) == '' and not known:
                status = 'NOT_REPORTABLE'
                reasons.append('outside target region/gene')

        if status == '' and cancer_type_match == 'NO' and (known or actionable):
            status = 'REVIEW'
            reasons.append('known/actionable event but cancer type mismatch; manual review')

        if status == '' and detectability == 'NO_BREAKPOINT_IN_TARGET' and str(row.get('SVTYPE', '')) == 'BND' and not known and not actionable:
            status = 'REVIEW'
            reasons.append('BND outside target detectability; panel limitation review')

        if status == '' and (lowmap == 'YES' or segdup == 'YES'):
            if evidence in ['HIGH'] and (known or actionable or relevant):
                status = 'REVIEW'
                reasons.append('low mappability/segdup region; manual review required')
            else:
                status = 'FILTERED'
                reasons.append('low mappability/segdup artifact risk')

        if status == '':
            if (known or actionable) and evidence in ['HIGH', 'MEDIUM']:
                if svtype == 'BND' and rna_support != 'YES':
                    status = 'REVIEW'
                    reasons.append('known/actionable DNA rearrangement without RNA support')
                elif svtype == 'BND' and kinase_retained in ['NO', 'OUT_OF_FRAME']:
                    status = 'REVIEW'
                    reasons.append('functional fusion evidence is not clearly retained')
                else:
                    status = 'REPORTABLE'
                    reasons.append('known/actionable event with sufficient evidence')
            elif relevant and evidence in ['HIGH', 'MEDIUM']:
                if svtype == 'BND' and rna_support != 'YES':
                    status = 'REVIEW'
                    reasons.append('DNA-only cancer-gene rearrangement without RNA support')
                elif svtype in ['DEL', 'DUP'] and cnv_support == 'YES':
                    status = 'REVIEW'
                    reasons.append('cancer/target gene SV with CNV support; review for reporting')
                else:
                    status = 'REVIEW'
                    reasons.append('cancer/target gene SV; manual review required')
            elif evidence == 'HIGH':
                status = 'NOT_REPORTABLE'
                reasons.append('high evidence but no cancer/target/known event')
            else:
                status = 'FILTERED'
                reasons.append('not clinically relevant')

        if qc_status == 'WARN' and status == 'REPORTABLE':
            status = 'REVIEW'
            reasons.append('sample QC warning: %s' % qc_reason)

        if functional_status in ['DNA_ORIENTATION_ONLY', 'UNKNOWN'] and svtype == 'BND' and status == 'REPORTABLE':
            status = 'REVIEW'
            reasons.append('functional fusion status not fully resolved')

        if artifact_reason and artifact_reason not in reasons:
            reasons.append(artifact_reason)

        conf = 'HIGH' if status == 'REPORTABLE' and evidence == 'HIGH' else 'MEDIUM' if status in ['REPORTABLE', 'REVIEW'] else 'LOW'
        if status in ['QC_FAILED', 'FILTERED']:
            conf = 'LOW'

        evidence_levels.append(evidence)
        report_status.append(status)
        confidence.append(conf)
        review_reasons.append('; '.join([x for x in reasons if x]))

    df['QC_STATUS'] = [qc_status_map.get(str(x), 'PASS') for x in df['SAMPLE_ID'].astype(str).tolist()]
    df['EVIDENCE_LEVEL'] = evidence_levels
    df['CONFIDENCE'] = confidence
    df['REPORT_STATUS'] = report_status
    df['REVIEW_REASON'] = review_reasons

    preferred_cols = [
        'SAMPLE_ID', 'REPORT_STATUS', 'CONFIDENCE', 'EVIDENCE_LEVEL', 'REVIEW_REASON', 'QC_STATUS',
        'EVENT_NAME', 'SVTYPE', 'CHROM1', 'POS1', 'STRAND1', 'CHROM2', 'POS2', 'STRAND2', 'ORIENTATION', 'SVLEN',
        'LEFT_GENE', 'RIGHT_GENE', 'LEFT_EXON', 'RIGHT_EXON', 'EXONS_OVERLAPPED', 'GENE_PAIR', 'GENE_PAIR_AS_GIVEN', 'GENES_OVERLAPPED', 'SV_EFFECT',
        'KNOWN_EVENT', 'ACTIONABLE', 'CLINICAL_EVIDENCE', 'CANCER_TYPE_MATCH', 'FRAME_STATUS', 'KINASE_DOMAIN_RETAINED', 'FUNCTIONAL_FUSION_STATUS',
        'CANCER_GENE_HIT', 'TARGET_GENE_HIT', 'IN_TARGET_REGION', 'BREAKPOINT1_IN_TARGET', 'BREAKPOINT2_IN_TARGET', 'SV_DETECTABILITY',
        'CALLER_LIST', 'CALLER_COUNT', 'CALLER_AGREEMENT', 'PRIMARY_CALLER',
        'SPLIT_READS', 'PAIRED_READS', 'SUPPORT_READS', 'TOTAL_SUPPORT_READS', 'MANTA_SUPPORT', 'DELLY_SUPPORT', 'GRIDSS_SUPPORT',
        'NORMAL_SUPPORT_READS', 'NORMAL_SUPPORT_FLAG', 'RNA_SUPPORT', 'RNA_FUSION_NAME', 'RNA_JUNCTION_READS',
        'CNV_SUPPORT', 'CNV_TYPE', 'CNV_LOG2_RATIO', 'CNV_COPY_NUMBER', 'CNV_REGION',
        'PON_HIT', 'PON_OCCURRENCE', 'PON_MATCH_TYPE', 'BLACKLIST_HIT', 'LOW_MAPPABILITY_FLAG', 'SEGDUP_FLAG', 'ARTIFACT_REASON',
        'QUAL', 'FILTER', 'PRECISE', 'CIPOS', 'CIEND', 'EVENT', 'MATEID', 'SV_ID', 'ALT'
    ]
    cols = [c for c in preferred_cols if c in df.columns] + [c for c in df.columns if c not in preferred_cols]
    return df[cols]


def create_report_summary(final_df):
    if final_df is None or final_df.shape[0] == 0:
        return pd.DataFrame()
    rows = []
    statuses = ['REPORTABLE', 'REVIEW', 'LOW_CONFIDENCE', 'FILTERED', 'QC_FAILED', 'NOT_REPORTABLE']
    for sample_id, sub in final_df.groupby('SAMPLE_ID'):
        row = {'SAMPLE_ID': sample_id, 'TOTAL_SV': sub.shape[0]}
        for status in statuses:
            row[status] = (sub['REPORT_STATUS'] == status).sum()
        for svtype in sorted(sub['SVTYPE'].astype(str).unique()):
            row['N_' + svtype] = (sub['SVTYPE'].astype(str) == svtype).sum()
        rows.append(row)
    return pd.DataFrame(rows)
