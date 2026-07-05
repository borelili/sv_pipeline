#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
from svUtils import io_utils


def parse_flagstat(flagstat_file):
    summary = {
        'total_reads': '',
        'mapped_reads': '',
        'mapped_pct': '',
        'properly_paired_reads': '',
        'properly_paired_pct': '',
        'duplicate_reads': '',
        'duplicate_pct': ''
    }
    if not os.path.exists(flagstat_file):
        return summary

    total_reads = None
    mapped_reads = None
    duplicate_reads = None

    with open(flagstat_file) as f:
        for line in f:
            line = line.strip()
            if ' in total ' in line:
                total_reads = int(line.split()[0])
                summary['total_reads'] = total_reads
            elif ' mapped (' in line and 'primary mapped' not in line:
                mapped_reads = int(line.split()[0])
                summary['mapped_reads'] = mapped_reads
                if '(' in line and '%' in line:
                    summary['mapped_pct'] = line.split('(')[1].split('%')[0]
            elif ' properly paired (' in line:
                summary['properly_paired_reads'] = int(line.split()[0])
                if '(' in line and '%' in line:
                    summary['properly_paired_pct'] = line.split('(')[1].split('%')[0]
            elif ' duplicates' in line:
                duplicate_reads = int(line.split()[0])
                summary['duplicate_reads'] = duplicate_reads

    if total_reads and duplicate_reads is not None:
        summary['duplicate_pct'] = round(duplicate_reads * 100.0 / total_reads, 4)
    return summary


def compute_depth_summary(depth_file):
    if not os.path.exists(depth_file):
        return {'mean_depth': '', 'median_depth': '', 'covered_bases': '', 'pct_20x': '', 'pct_50x': '', 'pct_100x': ''}

    depths = []
    with open(depth_file) as f:
        for line in f:
            fs = line.rstrip('\n').split('\t')
            if len(fs) < 3:
                continue
            try:
                depths.append(int(fs[2]))
            except Exception:
                pass

    if len(depths) == 0: 
        return {'mean_depth': '', 'median_depth': '', 'covered_bases': 0, 'pct_20x': '', 'pct_50x': '', 'pct_100x': ''}

    s = pd.Series(depths)
    return {
        'mean_depth': round(float(s.mean()), 4),
        'median_depth': round(float(s.median()), 4), 
        'covered_bases': len(depths),
        'pct_20x': round(float((s >= 20).sum()) * 100.0 / len(s), 4),
        'pct_50x': round(float((s >= 50).sum()) * 100.0 / len(s), 4),
        'pct_100x': round(float((s >= 100).sum()) * 100.0 / len(s), 4)
    }

def run_bam_qc(sample_id, bam_role, bam, outdir, samtools, target_bed, log_file, rerun = False):
    os.makedirs(outdir, exist_ok = True)
    flagstat_file = os.path.join(outdir, sample_id + '_' + bam_role + '.flagstat.txt')
    idxstats_file = os.path.join(outdir, sample_id + '_' + bam_role + '.idxstats.txt')
    depth_file = os.path.join(outdir, sample_id + '_' + bam_role + '.target_depth.txt')

    io_utils.run_command('%s flagstat %s > %s' % (samtools, bam, flagstat_file), log_file, expected_files = [flagstat_file], rerun = rerun)
    # samtools flagstat tumor.bam > sample_tumor.flagstat.txt
    '''
    150000000 + 0 in total (QC-passed reads + QC-failed reads)
    0 + 0 secondary
    0 + 0 supplementary
    3500000 + 0 duplicates
    147000000 + 0 mapped (98.00% : N/A)
    150000000 + 0 paired in sequencing
    75000000 + 0 read1
    75000000 + 0 read2
    146000000 + 0 properly paired (97.33% : N/A)
    ...
    '''
    
    io_utils.run_command('%s idxstats %s > %s' % (samtools, bam, idxstats_file), log_file, expected_files = [idxstats_file], rerun = rerun)
    #samtools idxstats tumor.bam > sample_tumor.idxstats.txt
    
    flag_summary = parse_flagstat(flagstat_file)
    depth_summary = {'mean_depth': '', 'median_depth': '', 'covered_bases': '', 'pct_20x': '', 'pct_50x': '', 'pct_100x': ''}

    if target_bed:
        cmd = '%s depth -a -b %s %s > %s' % (samtools, target_bed, bam, depth_file)
        #    cmd = 'samtools depth -a -b target.bed tumor.bam > depth.txt'
        io_utils.run_command(cmd, log_file, expected_files = [depth_file], rerun = rerun)
        depth_summary = compute_depth_summary(depth_file)

    row = {'sample_id': sample_id, 'bam_role': bam_role, 'bam': bam}
    row.update(flag_summary)
    row.update(depth_summary)
    return row
