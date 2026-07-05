#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
from svUtils import io_utils


def align_fastq_to_bam(sample_id, fastq1, fastq2, reference, outdir, bwa, samtools, threads, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)
    bam = os.path.join(outdir, sample_id + '.sorted.bam')
    rg = '@RG\\tID:%s\\tSM:%s\\tPL:ILLUMINA' % (sample_id, sample_id)

    cmd = '%s mem -t %s -R "%s" %s %s %s | %s sort -@ %s -o %s -' % (
        bwa, threads, rg, reference, fastq1, fastq2, samtools, threads, bam
    )
    io_utils.run_command(cmd, log_file, expected_files = [bam], rerun = rerun)
    io_utils.run_command('%s index %s' % (samtools, bam), log_file, expected_files = [bam + '.bai'], rerun = rerun)
    return bam


def mark_duplicates(bam, outdir, picard, samtools, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)
    base = os.path.basename(bam).replace('.bam', '')
    marked_bam = os.path.join(outdir, base + '.markdup.bam')
    metrics = os.path.join(outdir, base + '.markdup.metrics.txt')

    cmd = '%s MarkDuplicates I=%s O=%s M=%s CREATE_INDEX=false VALIDATION_STRINGENCY=SILENT' % (
        picard, bam, marked_bam, metrics
    )
    io_utils.run_command(cmd, log_file, expected_files = [marked_bam, metrics], rerun = rerun)
    io_utils.run_command('%s index %s' % (samtools, marked_bam), log_file, expected_files = [marked_bam + '.bai'], rerun = rerun)
    return marked_bam

