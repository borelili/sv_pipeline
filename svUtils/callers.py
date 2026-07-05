#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import glob
from svUtils import io_utils


def find_manta_vcf(run_dir):
    candidates = [
        os.path.join(run_dir, 'results', 'variants', 'somaticSV.vcf.gz'),
        os.path.join(run_dir, 'results', 'variants', 'diploidSV.vcf.gz'),
        os.path.join(run_dir, 'results', 'variants', 'candidateSV.vcf.gz'),
        os.path.join(run_dir, 'results', 'variants', 'tumorSV.vcf.gz')
    ]
    for f in candidates:
        if os.path.exists(f):
            return f
    hits = glob.glob(os.path.join(run_dir, 'results', 'variants', '*.vcf.gz')) + glob.glob(os.path.join(run_dir, 'results', 'variants', '*.vcf'))
    if len(hits) > 0:
        return hits[0]
    return None


def run_manta(sample_id, mode, tumor_bam, normal_bam, sample_bam, reference, outdir, config_manta, manta_python, threads, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)

    if mode == 'tumor_normal':
        cmd = '%s --normalBam %s --tumorBam %s --referenceFasta %s --runDir %s' % (
            config_manta, normal_bam, tumor_bam, reference, outdir
        )
    elif mode == 'tumor_only':
        cmd = '%s --bam %s --referenceFasta %s --runDir %s' % (
            config_manta, tumor_bam, reference, outdir
        )
    else:
        cmd = '%s --bam %s --referenceFasta %s --runDir %s' % (
            config_manta, sample_bam, reference, outdir
        )

    workflow = os.path.join(outdir, 'runWorkflow.py')
    io_utils.run_command(cmd, log_file, expected_files = [workflow], rerun = rerun)
    
    cmd2 = '%s %s -m local -j %s' % (manta_python, workflow, threads) 
    
    io_utils.run_command(cmd2, log_file, expected_files = [], rerun = rerun)
    
    vcf = find_manta_vcf(outdir)
    if vcf is None:
        io_utils.write_log(log_file, 'WARNING: Manta VCF not found for sample %s in %s' % (sample_id, outdir))
    return vcf


def run_delly(sample_id, mode, tumor_bam, normal_bam, sample_bam, reference, outdir, delly, bcftools, exclude_bed, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)
    bcf = os.path.join(outdir, sample_id + '.delly.bcf')
    vcf = os.path.join(outdir, sample_id + '.delly.vcf')

    exclude_arg = ''
    if exclude_bed:
        exclude_arg = '-x %s' % exclude_bed

    if mode == 'tumor_normal':
        bam_args = '%s %s' % (tumor_bam, normal_bam)
    elif mode == 'tumor_only':
        bam_args = tumor_bam
    else:
        bam_args = sample_bam

    cmd1 = '%s call -g %s %s -o %s %s' % (delly, reference, exclude_arg, bcf, bam_args)
    io_utils.run_command(cmd1, log_file, expected_files = [bcf], rerun = rerun)
    
    cmd2 = '%s view %s > %s' % (bcftools, bcf, vcf)
    io_utils.run_command(cmd2, log_file, expected_files = [vcf], rerun = rerun)
    return vcf


def find_cnvkit_table(outdir):
    candidates = glob.glob(os.path.join(outdir, '*.cns')) + glob.glob(os.path.join(outdir, '*.call.cns'))
    if len(candidates) == 0:
        return None
    candidates = sorted(candidates)
    for f in candidates:
        if f.endswith('.call.cns'):
            return f
    return candidates[0]


def run_cnvkit(sample_id, mode, tumor_bam, normal_bam, sample_bam, reference, target_bed, outdir, cnvkit, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)

    if mode == 'tumor_normal':
        cmd = '%s batch %s --normal %s --targets %s --fasta %s --output-dir %s' % (
            cnvkit, tumor_bam, normal_bam, target_bed, reference, outdir
        )
    elif mode == 'tumor_only':
        cmd = '%s batch %s --targets %s --fasta %s --output-dir %s' % (
            cnvkit, tumor_bam, target_bed, reference, outdir
        )
    else:
        cmd = '%s batch %s --targets %s --fasta %s --output-dir %s' % (
            cnvkit, sample_bam, target_bed, reference, outdir
        )

    io_utils.run_command(cmd, log_file, expected_files = [], rerun = rerun)
    return find_cnvkit_table(outdir)
