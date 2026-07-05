#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Tiny demo for annotation -> evidence merge -> filtering.
It does not run Manta/Delly and does not require real BAM files.
"""

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd
from svUtils import annotation
from svUtils import evidence_merge
from svUtils import cnv_support
from svUtils import rna_support
from svUtils import pon_filter
from svUtils import filter_report


def main():
    outdir = 'demo_results'
    os.makedirs(outdir, exist_ok=True)

    sv_df = pd.DataFrame([
        {
            'SAMPLE_ID': 'DEMO001', 'CALLER': 'Manta', 'SV_ID': 'demo_bnd_1', 'CHROM1': 'chr2', 'POS1': 42522656,
            'STRAND1': '+', 'CHROM2': 'chr2', 'POS2': 29446394, 'STRAND2': '-', 'ORIENTATION': '+-',
            'SVTYPE': 'BND', 'SVLEN': '', 'ID': 'demo_bnd_1', 'REF': 'N', 'ALT': 'N]chr2:29446394]', 'QUAL': 900,
            'FILTER': 'PASS', 'PRECISE': 'True', 'CIPOS': '', 'CIEND': '', 'EVENT': 'EML4_ALK_demo', 'MATEID': '',
            'SPLIT_READS': 18, 'PAIRED_READS': 36, 'SUPPORT_READS': 54,
            'TUMOR_SPLIT_READS': 18, 'TUMOR_PAIRED_READS': 36, 'TUMOR_SUPPORT_READS': 54,
            'NORMAL_SPLIT_READS': 0, 'NORMAL_PAIRED_READS': 0, 'NORMAL_SUPPORT_READS': 0,
            'NORMAL_SUPPORT_FLAG': 'NO_NORMAL_EVIDENCE', 'RAW_INFO': '', 'CANCER_TYPE': 'NSCLC', 'SAMPLE_TYPE': 'tissue', 'TUMOR_PURITY': '0.45'
        },
        {
            'SAMPLE_ID': 'DEMO001', 'CALLER': 'Delly', 'SV_ID': 'demo_bnd_2', 'CHROM1': 'chr2', 'POS1': 42522680,
            'STRAND1': '+', 'CHROM2': 'chr2', 'POS2': 29446410, 'STRAND2': '-', 'ORIENTATION': '+-',
            'SVTYPE': 'BND', 'SVLEN': '', 'ID': 'demo_bnd_2', 'REF': 'N', 'ALT': 'N]chr2:29446410]', 'QUAL': 600,
            'FILTER': 'PASS', 'PRECISE': 'True', 'CIPOS': '', 'CIEND': '', 'EVENT': 'EML4_ALK_demo', 'MATEID': '',
            'SPLIT_READS': 8, 'PAIRED_READS': 16, 'SUPPORT_READS': 24,
            'TUMOR_SPLIT_READS': 8, 'TUMOR_PAIRED_READS': 16, 'TUMOR_SUPPORT_READS': 24,
            'NORMAL_SPLIT_READS': 0, 'NORMAL_PAIRED_READS': 0, 'NORMAL_SUPPORT_READS': 0,
            'NORMAL_SUPPORT_FLAG': 'NO_NORMAL_EVIDENCE', 'RAW_INFO': '', 'CANCER_TYPE': 'NSCLC', 'SAMPLE_TYPE': 'tissue', 'TUMOR_PURITY': '0.45'
        },
        {
            'SAMPLE_ID': 'DEMO001', 'CALLER': 'Manta', 'SV_ID': 'demo_del_1', 'CHROM1': 'chr9', 'POS1': 21967751,
            'STRAND1': '', 'CHROM2': 'chr9', 'POS2': 21995300, 'STRAND2': '', 'ORIENTATION': '',
            'SVTYPE': 'DEL', 'SVLEN': -27549, 'ID': 'demo_del_1', 'REF': 'N', 'ALT': '<DEL>', 'QUAL': 80,
            'FILTER': 'PASS', 'PRECISE': 'True', 'CIPOS': '', 'CIEND': '', 'EVENT': '', 'MATEID': '',
            'SPLIT_READS': 4, 'PAIRED_READS': 8, 'SUPPORT_READS': 12,
            'TUMOR_SPLIT_READS': 4, 'TUMOR_PAIRED_READS': 8, 'TUMOR_SUPPORT_READS': 12,
            'NORMAL_SPLIT_READS': 0, 'NORMAL_PAIRED_READS': 0, 'NORMAL_SUPPORT_READS': 0,
            'NORMAL_SUPPORT_FLAG': 'NO_NORMAL_EVIDENCE', 'RAW_INFO': '', 'CANCER_TYPE': 'NSCLC', 'SAMPLE_TYPE': 'tissue', 'TUMOR_PURITY': '0.45'
        }
    ])

    anno_df = annotation.annotate_sv_table(
        sv_df=sv_df,
        gene_bed='test_data/gene_regions.bed',
        target_bed='test_data/target_regions.bed',
        cancer_gene_list='test_data/cancer_genes.txt',
        target_gene_list='test_data/target_genes.txt',
        actionable_sv_db='test_data/actionable_sv_db.tsv',
        exon_bed='test_data/exon_regions.bed'
    )
    merged = evidence_merge.merge_sv_events(anno_df, distance=150)
    anno_df = annotation.annotate_sv_table(
        sv_df=merged,
        gene_bed='test_data/gene_regions.bed',
        target_bed='test_data/target_regions.bed',
        cancer_gene_list='test_data/cancer_genes.txt',
        target_gene_list='test_data/target_genes.txt',
        actionable_sv_db='test_data/actionable_sv_db.tsv',
        exon_bed='test_data/exon_regions.bed'
    )
    fusion_map = {'DEMO001': rna_support.read_fusion_file('test_data/demo_rna_fusion.tsv')}
    anno_df = rna_support.add_rna_support(anno_df, fusion_map)
    anno_df = cnv_support.add_cnv_support(anno_df, pd.DataFrame())
    anno_df = pon_filter.apply_artifact_filters(anno_df, blacklist_bed='test_data/blacklist.bed')

    final_df = filter_report.filter_and_report_sv(
        sv_df=anno_df,
        min_qual=20,
        min_sr=2,
        min_pr=4,
        min_svlen=50,
        target_only=False,
        keep_imprecise=True,
        qc_status_df=pd.DataFrame([{'SAMPLE_ID': 'DEMO001', 'QC_STATUS': 'PASS', 'QC_REASON': 'demo'}])
    )

    final_df.to_csv(os.path.join(outdir, 'demo_final_sv_calls.tsv'), sep='\t', index=False)
    print(final_df[['SAMPLE_ID', 'EVENT_NAME', 'SVTYPE', 'REPORT_STATUS', 'REVIEW_REASON']])
    print('Demo result:', os.path.join(outdir, 'demo_final_sv_calls.tsv'))


if __name__ == '__main__':
    main()
