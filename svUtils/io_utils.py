#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import subprocess
import pandas as pd
from datetime import datetime


def write_log(log_file, message):
    time_str = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    line = '[%s] %s' % (time_str, message)
    print(line)
    with open(log_file, 'a') as f:
        f.write(line + '\n')


def make_dirs(paths):
    for path in paths:
        os.makedirs(path, exist_ok=True)


def safe_name(value):
    value = str(value)
    for ch in [' ', '/', '\\', ':', ';', ',', '(', ')', '[', ']', '{', '}', '+', '*']:
        value = value.replace(ch, '_')
    while '__' in value:
        value = value.replace('__', '_')
    return value.strip('_')


def row_value(row, key):
    if key in row and str(row[key]) != '':
        return str(row[key])
    return ''


def write_table(df, tsv_path, excel_path=None):
    df.to_csv(tsv_path, sep='\t', index=False)
    if excel_path:
        df.to_excel(excel_path, index=False)


def check_file(path, label='file'):
    if path is None:
        return
    if not os.path.exists(path):
        raise FileNotFoundError('%s not found: %s' % (label, path))


def check_reference(reference):
    check_file(reference, 'reference FASTA')
    if not os.path.exists(reference + '.fai'):
        print('WARNING: reference FASTA index not found: %s.fai' % reference)
        print('         Please run: samtools faidx %s' % reference)


def read_sample_sheet(sample_tsv):
    check_file(sample_tsv, 'sample sheet')
    df = pd.read_csv(sample_tsv, sep='\t', dtype=str).fillna('')
    if 'sample_id' not in df.columns:
        raise ValueError('sample sheet must contain column: sample_id')
    if df['sample_id'].duplicated().any():
        duplicated = df.loc[df['sample_id'].duplicated(), 'sample_id'].tolist()
        raise ValueError('Duplicated sample_id found: %s' % ','.join(duplicated))
    return df


def has_existing_caller_vcf(row):
    return any([row_value(row, col) for col in ['manta_vcf', 'delly_vcf', 'gridss_vcf']])


def check_sample_sheet(samples, mode, skip_alignment):
    columns = set(samples.columns)
    if 'sample_id' not in columns:
        raise ValueError('sample sheet must contain column: sample_id')

    caller_cols = ['manta_vcf', 'delly_vcf', 'gridss_vcf']
    has_caller_input = any([c in columns and samples[c].astype(str).str.len().max() > 0 for c in caller_cols])

    if has_caller_input:
        for col in caller_cols:
            if col in columns:
                for path in [x for x in samples[col].astype(str).tolist() if x != '']:
                    check_file(path, col)
        for col in ['rna_fusion_file', 'cnv_file']:
            if col in columns:
                for path in [x for x in samples[col].astype(str).tolist() if x != '']:
                    check_file(path, col)
        return

    if mode == 'tumor_normal':
        required = ['sample_id', 'tumor_bam', 'normal_bam'] if skip_alignment else ['sample_id', 'tumor_fastq1', 'tumor_fastq2', 'normal_fastq1', 'normal_fastq2']
    elif mode == 'tumor_only':
        required = ['sample_id', 'tumor_bam'] if skip_alignment else ['sample_id', 'tumor_fastq1', 'tumor_fastq2']
    else:
        required = ['sample_id', 'bam'] if skip_alignment else ['sample_id', 'fastq1', 'fastq2']

    missing = [x for x in required if x not in columns]
    if len(missing) > 0:
        raise ValueError('sample sheet missing columns for mode=%s: %s' % (mode, ','.join(missing)))

    for col in required:
        if col == 'sample_id':
            continue
        empty_rows = samples[samples[col].astype(str).str.len() == 0]
        if empty_rows.shape[0] > 0:
            raise ValueError('Empty value found in column %s for samples: %s' % (col, ','.join(empty_rows['sample_id'].tolist())))
        if col.endswith('fastq1') or col.endswith('fastq2') or col.endswith('_bam') or col == 'bam':
            for path in samples[col].tolist():
                check_file(path, col)


def run_command(cmd, log_file, expected_files=None, rerun=False, workdir=None):
    if expected_files is None:
        expected_files = []
    if isinstance(expected_files, str):
        expected_files = [expected_files]

    if len(expected_files) > 0 and not rerun:
        if all([os.path.exists(f) for f in expected_files]):
            write_log(log_file, 'Skip existing output: %s' % ', '.join(expected_files))
            return

    write_log(log_file, 'Run command: %s' % cmd)
    p = subprocess.run(cmd, shell=True, cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        with open(log_file, 'a') as f:
            f.write(p.stdout + '\n')
        raise RuntimeError('Command failed with exit code %s: %s' % (p.returncode, cmd))

    for f in expected_files:
        if not os.path.exists(f):
            raise RuntimeError('Expected output not generated: %s' % f)


def check_bam(bam, samtools, log_file):
    check_file(bam, 'BAM')
    bai1 = bam + '.bai'
    bai2 = os.path.splitext(bam)[0] + '.bai'
    if not os.path.exists(bai1) and not os.path.exists(bai2):
        write_log(log_file, 'BAM index not found. Creating index for %s' % bam)
        run_command('%s index %s' % (samtools, bam), log_file, expected_files=[bai1])


def read_list_file(path):
    if path is None:
        return set()
    check_file(path, 'list file')
    values = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line == '' or line.startswith('#'):
                continue
            values.append(line.split()[0])
    return set(values)
