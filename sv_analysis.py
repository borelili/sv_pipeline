#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Tumor SV product-style pipeline.

Main flow:
    BAM/FASTQ or caller VCFs -> SV caller parsing -> gene/exon annotation
    -> multi-caller merge -> RNA/CNV/PON/QC evidence -> final report.
"""

import os
import argparse
import pandas as pd

from svUtils import io_utils
from svUtils import align
from svUtils import qc
from svUtils import callers
from svUtils import parser_sv
from svUtils import annotation
from svUtils import evidence_merge
from svUtils import qc_gate
from svUtils import cnv_support
from svUtils import rna_support
from svUtils import pon_filter
from svUtils import filter_report
from svUtils import validation


def make_output_dirs(outdir):
    subdirs = {
        'align': os.path.join(outdir, '01_Alignment'),
        'qc': os.path.join(outdir, '02_BamQC'),
        'calling': os.path.join(outdir, '03_SVCalling'),
        'normalized': os.path.join(outdir, '04_Normalized'),
        'annotation': os.path.join(outdir, '05_Annotation'),
        'filtered': os.path.join(outdir, '06_Filtered'),
        'report': os.path.join(outdir, '07_Report'),
        'validation': os.path.join(outdir, '08_Validation'),
        'logs': os.path.join(outdir, 'logs')
    }
    io_utils.make_dirs([outdir] + list(subdirs.values()))
    return subdirs


def build_parser():
    parser = argparse.ArgumentParser(description='Tumor SV product-style pipeline')
    parser.add_argument('-sample', required=True, help='Sample sheet TSV file')
    parser.add_argument('-reference', required=True, help='Reference genome FASTA')
    parser.add_argument('-output', default='results_sv', help='Output directory')
    parser.add_argument('-mode', default='tumor_normal', choices=['tumor_normal', 'tumor_only', 'germline'], help='Analysis mode')
    parser.add_argument('-threads', type=int, default=8, help='Threads')
    parser.add_argument('-skip_alignment', action='store_true', help='Use BAM files from sample sheet')
    parser.add_argument('-rerun', action='store_true', help='Re-run commands even if output files exist')

    parser.add_argument('--bwa', default='bwa', help='bwa command')
    parser.add_argument('--samtools', default='samtools', help='samtools command')
    parser.add_argument('--picard', default='picard', help='picard command')
    parser.add_argument('--markdup', action='store_true', help='Mark duplicates after alignment')
    parser.add_argument('--manta-config', default='configManta.py', help='Manta configManta.py command')
    parser.add_argument('--manta-python', default='python', help='Python command for running Manta workflow')
    parser.add_argument('--run-delly', action='store_true', help='Run Delly SV caller')
    parser.add_argument('--delly', default='delly', help='delly command')
    parser.add_argument('--bcftools', default='bcftools', help='bcftools command')
    parser.add_argument('--run-cnvkit', action='store_true', help='Run CNVkit and use it as CNV support')
    parser.add_argument('--cnvkit', default='cnvkit.py', help='cnvkit.py command')

    parser.add_argument('--target-bed', default=None, help='Target/capture BED file')
    parser.add_argument('--blacklist-bed', default=None, help='Blacklist BED file')
    parser.add_argument('--low-mappability-bed', default=None, help='Low mappability BED file')
    parser.add_argument('--segdup-bed', default=None, help='Segmental duplication BED file')
    parser.add_argument('--pon-sv-db', default=None, help='Panel-of-normals recurrent SV/artifact TSV')
    parser.add_argument('--gene-bed', default=None, help='Gene BED file: chrom start end gene')
    parser.add_argument('--exon-bed', default=None, help='Optional exon BED: chrom start end gene;exon;transcript [score strand]')
    parser.add_argument('--cancer-gene-list', default=None, help='Cancer gene list')
    parser.add_argument('--target-gene-list', default=None, help='Reportable target gene list')
    parser.add_argument('--known-sv-db', default=None, help='Known SV/fusion event database TSV')
    parser.add_argument('--actionable-sv-db', default=None, help='Actionable SV database TSV')
    parser.add_argument('--kinase-domain-db', default=None, help='Optional kinase/domain retention TSV')
    parser.add_argument('--truth-sv', default=None, help='Truth SV table for validation')

    parser.add_argument('--min-qual', type=float, default=20.0, help='Minimum SV QUAL')
    parser.add_argument('--min-sr', type=int, default=2, help='Minimum split-read support')
    parser.add_argument('--min-pr', type=int, default=4, help='Minimum paired-read support')
    parser.add_argument('--min-normal-support', type=int, default=3, help='Normal support reads threshold')
    parser.add_argument('--min-svlen', type=int, default=50, help='Minimum SV length for DEL/DUP/INV/INS')
    parser.add_argument('--merge-window', type=int, default=150, help='Breakpoint merge window')
    parser.add_argument('--validation-window', type=int, default=500, help='Breakpoint validation window')
    parser.add_argument('--target-only', action='store_true', help='Only keep target/cancer/known events')
    parser.add_argument('--artifact-window', type=int, default=50, help='Window for PON/blacklist/lowmap/segdup breakpoint overlap')
    parser.add_argument('--pon-occurrence-threshold', type=int, default=2, help='Minimum PON occurrence for recurrent artifact')
    parser.add_argument('--keep-imprecise', action='store_true', help='Keep imprecise breakpoints if evidence is sufficient')

    parser.add_argument('--qc-min-depth', type=float, default=100, help='Minimum target mean depth for QC PASS')
    parser.add_argument('--qc-min-mapped-pct', type=float, default=90, help='Minimum mapped percent')
    parser.add_argument('--qc-max-duplicate-pct', type=float, default=80, help='Maximum duplicate percent')
    parser.add_argument('--qc-min-pct-100x', type=float, default=50, help='Minimum percent target bases at 100x')
    parser.add_argument('--export-raw-vcf-table', action='store_true', help='Export raw parsed caller tables to xlsx')
    return parser


def check_optional_inputs(args):
    optional_files = [
        (args.target_bed, 'target BED'),
        (args.blacklist_bed, 'blacklist BED'),
        (args.low_mappability_bed, 'low mappability BED'),
        (args.segdup_bed, 'segdup BED'),
        (args.pon_sv_db, 'PON SV database'),
        (args.gene_bed, 'gene BED'),
        (args.exon_bed, 'exon BED'),
        (args.kinase_domain_db, 'kinase/domain database'),
        (args.cancer_gene_list, 'cancer gene list'),
        (args.target_gene_list, 'target gene list'),
        (args.known_sv_db, 'known SV database'),
        (args.actionable_sv_db, 'actionable SV database'),
        (args.truth_sv, 'truth SV table')
    ]
    for path, label in optional_files:
        if path:
            io_utils.check_file(path, label)


def load_and_check_inputs(args):
    samples = io_utils.read_sample_sheet(args.sample)
    io_utils.check_reference(args.reference)
    io_utils.check_sample_sheet(samples, args.mode, args.skip_alignment)
    check_optional_inputs(args)
    return samples


def make_sample_dirs(out, sample_id):
    safe = io_utils.safe_name(sample_id)
    sample_dirs = {
        'align': os.path.join(out['align'], safe),
        'qc': os.path.join(out['qc'], safe),
        'calling': os.path.join(out['calling'], safe),
        'normalized': os.path.join(out['normalized'], safe)
    }
    io_utils.make_dirs(sample_dirs.values())
    return sample_dirs


def prepare_bams(row, args, sample_align_dir, log_file):
    sample_id = str(row['sample_id'])
    tumor_bam = normal_bam = sample_bam = None

    has_caller_vcf = any([io_utils.row_value(row, c) for c in ['manta_vcf', 'delly_vcf', 'gridss_vcf']])
    if args.skip_alignment:
        if args.mode in ['tumor_normal', 'tumor_only']:
            tumor_bam = io_utils.row_value(row, 'tumor_bam')
            normal_bam = io_utils.row_value(row, 'normal_bam')
            if tumor_bam:
                io_utils.check_bam(tumor_bam, args.samtools, log_file)
            if normal_bam:
                io_utils.check_bam(normal_bam, args.samtools, log_file)
            if not tumor_bam and not has_caller_vcf:
                raise ValueError('sample %s has neither tumor_bam nor caller VCF input' % sample_id)
        
        else:
            sample_bam = io_utils.row_value(row, 'bam')
            if sample_bam:
                io_utils.check_bam(sample_bam, args.samtools, log_file)
            if not sample_bam and not has_caller_vcf:
                raise ValueError('sample %s has neither bam nor caller VCF input' % sample_id)
        return tumor_bam, normal_bam, sample_bam
    
    if args.mode in ['tumor_normal', 'tumor_only']:
        tumor_bam = align.align_fastq_to_bam(sample_id + '_tumor', row['tumor_fastq1'], row['tumor_fastq2'], args.reference, sample_align_dir, args.bwa, args.samtools, args.threads, log_file, args.rerun)
        if args.markdup: 
            tumor_bam = align.mark_duplicates(tumor_bam, sample_align_dir, args.picard, args.samtools, log_file, args.rerun)
        
        if args.mode == 'tumor_normal':
            normal_bam = align.align_fastq_to_bam(sample_id + '_normal', row['normal_fastq1'], row['normal_fastq2'], args.reference, sample_align_dir, args.bwa, args.samtools, args.threads, log_file, args.rerun)
            if args.markdup:
                normal_bam = align.mark_duplicates(normal_bam, sample_align_dir, args.picard, args.samtools, log_file, args.rerun)
    else:
        sample_bam = align.align_fastq_to_bam(sample_id, row['fastq1'], row['fastq2'], args.reference, sample_align_dir, args.bwa, args.samtools, args.threads, log_file, args.rerun)
        if args.markdup:
            sample_bam = align.mark_duplicates(sample_bam, sample_align_dir, args.picard, args.samtools, log_file, args.rerun)
    return tumor_bam, normal_bam, sample_bam

def run_bam_qc(sample_id, tumor_bam, normal_bam, sample_bam, args, sample_qc_dir, log_file):
    rows = []
    for role, bam in [('tumor', tumor_bam), ('normal', normal_bam), ('sample', sample_bam)]:
        if not bam:
            continue
        qc_dir = os.path.join(sample_qc_dir, role)
        os.makedirs(qc_dir, exist_ok=True)
        rows.append(qc.run_bam_qc(sample_id, role, bam, qc_dir, args.samtools, args.target_bed, log_file, args.rerun))
    return rows

def collect_caller_vcfs(row, sample_id, tumor_bam, normal_bam, sample_bam, args, sample_call_dir, log_file):
    vcf_files = []
    summary = []

    manta_vcf = io_utils.row_value(row, 'manta_vcf')
    if manta_vcf:
        vcf_files.append(('Manta', manta_vcf))
        summary.append({'sample_id': sample_id, 'caller': 'Manta', 'status': 'PROVIDED', 'vcf': manta_vcf})
    elif tumor_bam or sample_bam:
        manta_vcf = callers.run_manta(sample_id, args.mode, tumor_bam, normal_bam, sample_bam, args.reference, os.path.join(sample_call_dir, 'manta'), args.manta_config, args.manta_python, args.threads, log_file, args.rerun)
        status = 'DONE' if manta_vcf else 'FAILED_OR_MISSING'
        summary.append({'sample_id': sample_id, 'caller': 'Manta', 'status': status, 'vcf': manta_vcf or ''})
        if manta_vcf:
            vcf_files.append(('Manta', manta_vcf))


    delly_vcf = io_utils.row_value(row, 'delly_vcf')
    if delly_vcf:
        vcf_files.append(('Delly', delly_vcf))
        summary.append({'sample_id': sample_id, 'caller': 'Delly', 'status': 'PROVIDED', 'vcf': delly_vcf})
    elif args.run_delly and (tumor_bam or sample_bam):
        delly_vcf = callers.run_delly(sample_id, args.mode, tumor_bam, normal_bam, sample_bam, args.reference, os.path.join(sample_call_dir, 'delly'), args.delly, args.bcftools, args.blacklist_bed, log_file, args.rerun)
        status = 'DONE' if delly_vcf else 'FAILED_OR_MISSING'
        summary.append({'sample_id': sample_id, 'caller': 'Delly', 'status': status, 'vcf': delly_vcf or ''})
        if delly_vcf:
            vcf_files.append(('Delly', delly_vcf))


    gridss_vcf = io_utils.row_value(row, 'gridss_vcf')
    if gridss_vcf:
        vcf_files.append(('GRIDSS', gridss_vcf))
        summary.append({'sample_id': sample_id, 'caller': 'GRIDSS', 'status': 'PROVIDED', 'vcf': gridss_vcf})

    return vcf_files, summary


def collect_cnv_support(row, sample_id, tumor_bam, normal_bam, sample_bam, args, sample_call_dir, sample_norm_dir, log_file):
    cnv_file = io_utils.row_value(row, 'cnv_file')
    if cnv_file:
        return cnv_support.parse_cnvkit_table(cnv_file, sample_id)
    if not args.run_cnvkit or not args.target_bed or not (tumor_bam or sample_bam):
        return pd.DataFrame()

    cnv_table = callers.run_cnvkit(sample_id, args.mode, tumor_bam, normal_bam, sample_bam, args.reference, args.target_bed, os.path.join(sample_call_dir, 'cnvkit'), args.cnvkit, log_file, args.rerun)
    cnv_df = cnv_support.parse_cnvkit_table(cnv_table, sample_id)
    if cnv_df.shape[0] > 0:
        cnv_df.to_csv(os.path.join(sample_norm_dir, io_utils.safe_name(sample_id) + '_cnv_support.tsv'), sep='\t', index=False)
    return cnv_df


def parse_caller_vcfs(sample_id, vcf_files, args, sample_norm_dir, sample_row=None):
    parsed = []
    for caller_name, vcf_file in vcf_files:
        sv_df = parser_sv.parse_sv_vcf(vcf_file, sample_id, caller_name, args.mode, args.min_svlen, args.min_normal_support)
        if sv_df.shape[0] > 0 and sample_row is not None:
            for src, dest in [('patient_id', 'PATIENT_ID'), ('sample_type', 'SAMPLE_TYPE'), ('cancer_type', 'CANCER_TYPE'), ('tumor_purity', 'TUMOR_PURITY')]:
                if src in sample_row:
                    sv_df[dest] = sample_row.get(src, '')
        if sv_df.shape[0] > 0:
            parsed.append(sv_df)
            sv_df.to_csv(os.path.join(sample_norm_dir, io_utils.safe_name(sample_id) + '_' + caller_name + '_raw_sv.tsv'), sep='\t', index=False)
    if len(parsed) == 0:
        return pd.DataFrame()
    return pd.concat(parsed, axis=0, ignore_index=True)


def process_sample(row, args, out, log_file):
    sample_id = str(row['sample_id'])
    sample_dirs = make_sample_dirs(out, sample_id)
    io_utils.write_log(log_file, 'Processing sample: %s' % sample_id)

    tumor_bam, normal_bam, sample_bam = prepare_bams(row, args, sample_dirs['align'], log_file)
    bam_qc_rows = run_bam_qc(sample_id, tumor_bam, normal_bam, sample_bam, args, sample_dirs['qc'], log_file)

    vcf_files, caller_rows = collect_caller_vcfs(row, sample_id, tumor_bam, normal_bam, sample_bam, args, sample_dirs['calling'], log_file)
    cnv_df = collect_cnv_support(row, sample_id, tumor_bam, normal_bam, sample_bam, args, sample_dirs['calling'], sample_dirs['normalized'], log_file)
    sv_df = parse_caller_vcfs(sample_id, vcf_files, args, sample_dirs['normalized'], row)

    if sv_df.shape[0] == 0:
        io_utils.write_log(log_file, 'No SV records parsed for sample: %s' % sample_id)

    return {
        'sample_id': sample_id,
        'raw_sv': sv_df,
        'cnv': cnv_df,
        'bam_qc_rows': bam_qc_rows,
        'caller_rows': caller_rows
    }


def process_all_samples(samples, args, out, log_file):
    raw_tables = []
    cnv_tables = []
    bam_qc_rows = []
    caller_rows = []

    for i in range(samples.shape[0]):
        result = process_sample(samples.iloc[i].to_dict(), args, out, log_file)
        
        if result['raw_sv'].shape[0] > 0:
            raw_tables.append(result['raw_sv'])
        if result['cnv'].shape[0] > 0:
            cnv_tables.append(result['cnv'])
        bam_qc_rows.extend(result['bam_qc_rows'])
        caller_rows.extend(result['caller_rows'])

    return raw_tables, cnv_tables, bam_qc_rows, caller_rows


def save_qc_and_caller_tables(bam_qc_rows, caller_rows, out):
    bam_qc_df = pd.DataFrame(bam_qc_rows)
    if bam_qc_df.shape[0] > 0:
        io_utils.write_table(bam_qc_df, os.path.join(out['qc'], 'bam_qc_summary.tsv'), os.path.join(out['qc'], 'bam_qc_summary.xlsx'))

    caller_df = pd.DataFrame(caller_rows)
    if caller_df.shape[0] > 0:
        io_utils.write_table(caller_df, os.path.join(out['calling'], 'caller_summary.tsv'), os.path.join(out['calling'], 'caller_summary.xlsx'))

    return bam_qc_df, caller_df


def save_raw_sv(raw_tables, out, export_xlsx=False):
    if len(raw_tables) == 0:
        return pd.DataFrame(), ''
    raw_sv_df = pd.concat(raw_tables, axis=0, ignore_index=True)
    raw_tsv = os.path.join(out['normalized'], 'all_samples_raw_sv.tsv')
    raw_sv_df.to_csv(raw_tsv, sep='\t', index=False)
    if export_xlsx:
        raw_sv_df.to_excel(os.path.join(out['normalized'], 'all_samples_raw_sv.xlsx'), index=False)
    return raw_sv_df, raw_tsv

def annotate_and_merge(raw_sv_df, args, out):
    anno_pre = annotation.annotate_sv_table(
        raw_sv_df,
        args.gene_bed,
        args.target_bed,
        args.cancer_gene_list,
        args.target_gene_list,
        args.known_sv_db,
        args.actionable_sv_db,
        exon_bed=args.exon_bed,
        kinase_domain_db=args.kinase_domain_db
    )
    merged_df = evidence_merge.merge_sv_events(anno_pre, args.merge_window)
    merged_tsv = os.path.join(out['normalized'], 'all_samples_merged_sv.tsv')
    merged_df.to_csv(merged_tsv, sep='\t', index=False)
    anno_df = annotation.annotate_sv_table(
        merged_df,
        args.gene_bed,
        args.target_bed,
        args.cancer_gene_list,
        args.target_gene_list,
        args.known_sv_db,
        args.actionable_sv_db,
        exon_bed=args.exon_bed,
        kinase_domain_db=args.kinase_domain_db
    )
    return anno_df

def add_external_evidence(anno_df, cnv_tables, samples, args):
    fusion_map = rna_support.build_sample_fusion_map(samples)
    anno_df = rna_support.add_rna_support(anno_df, fusion_map)

    cnv_df_all = pd.concat(cnv_tables, axis=0, ignore_index=True) if len(cnv_tables) > 0 else pd.DataFrame()
    anno_df = cnv_support.add_cnv_support(anno_df, cnv_df_all)

    anno_df = pon_filter.apply_artifact_filters(
        anno_df,
        args.pon_sv_db,
        args.blacklist_bed,
        args.low_mappability_bed,
        args.segdup_bed,
        args.artifact_window,
        args.pon_occurrence_threshold
    )
    return anno_df


def save_annotation(anno_df, out):
    anno_tsv = os.path.join(out['annotation'], 'all_samples_annotated_sv.tsv')
    io_utils.write_table(anno_df, anno_tsv, os.path.join(out['annotation'], 'all_samples_annotated_sv.xlsx'))
    return anno_tsv


def build_qc_status(bam_qc_df, args, out):
    qc_status_df = qc_gate.build_qc_status_table(
        bam_qc_df,
        args.qc_min_depth,
        args.qc_min_mapped_pct,
        args.qc_max_duplicate_pct,
        args.qc_min_pct_100x
    )
    if qc_status_df.shape[0] > 0:
        qc_status_df.to_csv(os.path.join(out['qc'], 'sample_qc_status.tsv'), sep='\t', index=False)
    return qc_status_df


def save_final_reports(anno_df, qc_status_df, args, out):
    final_df = filter_report.filter_and_report_sv(
        sv_df=anno_df,
        min_qual=args.min_qual,
        min_sr=args.min_sr,
        min_pr=args.min_pr,
        min_svlen=args.min_svlen,
        target_only=args.target_only,
        keep_imprecise=args.keep_imprecise,
        qc_status_df=qc_status_df
    )
    final_tsv = os.path.join(out['filtered'], 'final_sv_calls.tsv')
    io_utils.write_table(final_df, final_tsv, os.path.join(out['filtered'], 'final_sv_calls.xlsx'))

    report_df = filter_report.create_report_summary(final_df)
    report_tsv = os.path.join(out['report'], 'sv_report_summary.tsv')
    io_utils.write_table(report_df, report_tsv, os.path.join(out['report'], 'sv_report_summary.xlsx'))
    return final_tsv, report_tsv


def main():
    args = build_parser().parse_args()
    out = make_output_dirs(args.output)
    log_file = os.path.join(out['logs'], 'sv_pipeline.log')
    io_utils.write_log(log_file, 'SV pipeline started')

    samples = load_and_check_inputs(args)
    raw_tables, cnv_tables, bam_qc_rows, caller_rows = process_all_samples(samples, args, out, log_file)
    bam_qc_df, caller_df = save_qc_and_caller_tables(bam_qc_rows, caller_rows, out)

    raw_sv_df, raw_tsv = save_raw_sv(raw_tables, out, args.export_raw_vcf_table)
    if raw_sv_df.shape[0] == 0:
        io_utils.write_log(log_file, 'No SV records found. Pipeline finished without final calls.')
        print('No SV records found. Please check caller outputs and logs.')
        return

    anno_df = annotate_and_merge(raw_sv_df, args, out)
    anno_df = add_external_evidence(anno_df, cnv_tables, samples, args)
    save_annotation(anno_df, out)

    qc_status_df = build_qc_status(bam_qc_df, args, out)
    final_tsv, report_tsv = save_final_reports(anno_df, qc_status_df, args, out)

    if args.truth_sv:
        validation.run_validation(args.truth_sv, final_tsv, out['validation'], args.validation_window)

    io_utils.write_log(log_file, 'SV pipeline finished')
    print('SV pipeline finished')
    print('Final SV calls:', final_tsv)
    print('Report summary:', report_tsv)


if __name__ == '__main__':
    main()
