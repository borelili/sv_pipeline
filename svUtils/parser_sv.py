#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import gzip
import pandas as pd


def open_text(path):
    if str(path).endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path)


def parse_info(info_str):
    info = {}
    if info_str in ['', '.', None]:
        return info
    for item in str(info_str).split(';'):
        if item == '':
            continue
        if '=' in item:
            key, value = item.split('=', 1)
            info[key] = value
        else:
            info[item] = True
    return info


def parse_format(format_keys, sample_value):
    out = {}
    if format_keys in ['', '.', None] or sample_value in ['', '.', None]:
        return out
    keys = str(format_keys).split(':')
    vals = str(sample_value).split(':')
    for i in range(min(len(keys), len(vals))):
        out[keys[i]] = vals[i]
    return out


def number(value, default=0):
    try:
        if value in ['', '.', None] or pd.isna(value):
            return default
        return float(str(value).split(',')[-1])
    except Exception:
        return default


def int_number(value, default=0):
    try:
        return int(number(value, default))
    except Exception:
        return default


def support_from_pair(value):
    if value in ['', '.', None]:
        return 0
    parts = str(value).split(',')
    if len(parts) >= 2:
        return int_number(parts[-1])
    return int_number(value)

def extract_bnd_mate(alt):
    m = re.search(r'[\[\]]([^:\[\]]+):(\d+)[\[\]]', str(alt))
    if not m:
        return '', ''
    return m.group(1), int(m.group(2))


def parse_bnd_orientation(alt):
    alt = str(alt)
    chrom2, pos2 = extract_bnd_mate(alt)
    strand1 = ''
    strand2 = ''
    pattern = ''

    if '[' not in alt and ']' not in alt:
        return strand1, strand2, '', pattern

    if alt.startswith('[') or alt.startswith(']'):
        strand1 = '-'
        pattern = 'mate_before_local'
    else:
        strand1 = '+'
        pattern = 'local_before_mate'

    if '[' in alt:
        strand2 = '+'
        bracket = 'left_bracket'
    else:
        strand2 = '-'
        bracket = 'right_bracket'

    orientation = strand1 + strand2 if strand1 and strand2 else ''
    return strand1, strand2, orientation, pattern + '|' + bracket

def infer_svtype(alt, info):
    svtype = str(info.get('SVTYPE', ''))
    if svtype:
        return svtype

    if alt.startswith('<') and alt.endswith('>'):
        return alt[1:-1]        # <DEL> → 'DEL', <DUP:TANDEM> → 'DUP:TANDEM'

    if '[' in alt or ']' in alt:
        return 'BND'

    return 'UNK'

def infer_chrom2_pos2(chrom, pos, alt, info, svtype):
    if svtype == 'BND':
        chrom2, pos2 = extract_bnd_mate(alt)
        if chrom2 != '':
            return chrom2, int(pos2)

    end = info.get('END', '')
    if end:
        return chrom, int(end)

    svlen = info.get('SVLEN', '')
    if svlen:
        return chrom, int(pos) + abs(int(svlen))

    return chrom, int(pos)


def infer_svlen(pos1, pos2, info, svtype):
    value = info.get('SVLEN', '')
    if value not in ['', '.', None]:
        try:
            return int(str(value).split(',')[0])
        except Exception:
            pass
    if svtype in ['DEL', 'DUP', 'INV']:
        try:
            return int(pos2) - int(pos1)
        except Exception:
            return ''
    return ''


def pick_sample_columns(sample_names, caller):
    caller_l = str(caller).lower()
    if len(sample_names) == 0:
        return None, None
    if len(sample_names) == 1:
        return 0, None

    # The runner writes Delly BAMs as tumor,normal; Manta somatic VCF is usually normal,tumor.
    if caller_l == 'delly':
        return 0, 1
    return len(sample_names) - 1, 0


def parse_manta_support(fmt):
    sr = support_from_pair(fmt.get('SR', '')) # SR = split-read
    pr = support_from_pair(fmt.get('PR', '')) # PR = paired-read
    support = sr + pr
    return sr, pr, support


def parse_delly_support(fmt):
    # Delly FORMAT commonly uses DV/RV as variant PE/SR support.
    pr = int_number(fmt.get('DV',          # DV = discordant variant (PE support)
        fmt.get('PE',
            fmt.get('PR', 0))))
    
    sr = int_number(fmt.get('RV',          # RV = split-read variant
            fmt.get('SR', 0)))
    support = sr + pr
    return sr, pr, support


def parse_gridss_support(fmt, info):
    sr = int_number(fmt.get('SR', info.get('SR', 0)))
    pr = int_number(fmt.get('RP', info.get('RP', info.get('PE', 0))))
    assembly = int_number(fmt.get('AS', info.get('AS', 0))) + int_number(fmt.get('RAS', info.get('RAS', 0)))
    support = sr + pr + assembly
    return sr, pr, support

def assembly_support_for_caller(caller, fmt, info):
    caller_l = str(caller).lower()
    if caller_l == 'gridss':
        return int_number(fmt.get('AS', info.get('AS', 0))) + int_number(fmt.get('RAS', info.get('RAS', 0)))
    return int_number(fmt.get('AS', info.get('AS', 0)))


def parse_generic_support(fmt, info):
    sr = support_from_pair(fmt.get('SR', info.get('SR', 0)))
    pr = support_from_pair(fmt.get('PR', info.get('PR', info.get('PE', 0))))
    su = support_from_pair(fmt.get('SU', info.get('SU', 0)))
    if sr + pr == 0 and su > 0:
        sr = su
    support = sr + pr
    return sr, pr, support


def parse_support_for_caller(caller, fmt, info):
    caller_l = str(caller).lower()
    if caller_l == 'manta':
        return parse_manta_support(fmt)
    if caller_l == 'delly':
        return parse_delly_support(fmt)
    if caller_l == 'gridss':
        return parse_gridss_support(fmt, info)
    return parse_generic_support(fmt, info)

def normal_filter_status(tumor_support, normal_support, min_normal_support=3):
    if normal_support >= min_normal_support:
        return 'FILTERED_NORMAL_SUPPORT'
    
    if normal_support > 0 and tumor_support <= normal_support * 2:
        return 'REVIEW_NORMAL_BACKGROUND'
    
    if normal_support > 0:
        return 'LOW_NORMAL_BACKGROUND'
    
    return 'NO_NORMAL_EVIDENCE'

def make_sv_id(sample_id, caller, var_id, chrom1, pos1, chrom2, pos2, svtype):
    if var_id not in ['', '.', None]:
        return str(var_id)
    return '%s_%s_%s_%s_%s_%s_%s' % (sample_id, caller, svtype, chrom1, pos1, chrom2, pos2)


def parse_sv_vcf(vcf_file, sample_id, caller, mode='tumor_normal', min_svlen=50, min_normal_support=3):
    rows = []
    if vcf_file is None or str(vcf_file) == '' or not os.path.exists(vcf_file):
        return pd.DataFrame()

    sample_names = []
    with open_text(vcf_file) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                header = line.split('\t')
                sample_names = header[9:]
                continue
            if line.startswith('#') or line == '':
                continue

            fs = line.split('\t')
            if len(fs) < 8:
                continue

            chrom1 = fs[0]
            pos1 = int(fs[1])
            ref = fs[3]
            alt = fs[4]
            info = parse_info(fs[7])
            svtype = infer_svtype(alt, info)
            chrom2, pos2 = infer_chrom2_pos2(chrom1, pos1, alt, info, svtype)
            svlen = infer_svlen(pos1, pos2, info, svtype)

            if svtype in ['DEL', 'DUP', 'INV', 'INS']:
                try:
                    if abs(int(float(svlen))) < min_svlen:
                        continue
                except Exception:
                    pass

            fmt_keys = fs[8] if len(fs) > 8 else ''
            tumor_idx, normal_idx = pick_sample_columns(sample_names, caller)
            tumor_fmt = {}
            normal_fmt = {}
            tumor_sample_col = ''
            normal_sample_col = ''

            if tumor_idx is not None and len(fs) > 9 + tumor_idx:
                tumor_fmt = parse_format(fmt_keys, fs[9 + tumor_idx])
                tumor_sample_col = sample_names[tumor_idx] if tumor_idx < len(sample_names) else ''
            if normal_idx is not None and len(fs) > 9 + normal_idx:
                normal_fmt = parse_format(fmt_keys, fs[9 + normal_idx])
                normal_sample_col = sample_names[normal_idx] if normal_idx < len(sample_names) else ''

            tumor_sr, tumor_pr, tumor_support = parse_support_for_caller(caller, tumor_fmt, info)
            normal_sr, normal_pr, normal_support = parse_support_for_caller(caller, normal_fmt, info)
            tumor_assembly = assembly_support_for_caller(caller, tumor_fmt, info)
            normal_assembly = assembly_support_for_caller(caller, normal_fmt, info)

            # For germline/single-sample VCFs, expose the sample support in both generic and tumor columns.
            if mode == 'germline' and tumor_support == 0:
                tumor_sr, tumor_pr, tumor_support = parse_support_for_caller(caller, tumor_fmt, info)

            try:
                qual = float(fs[5]) if fs[5] not in ['.', ''] else 0.0
            except Exception:
                qual = 0.0

            strand1, strand2, orientation, bnd_pattern = parse_bnd_orientation(alt)
            precise = 'False' if 'IMPRECISE' in info else 'True'
            event = info.get('EVENT', '')
            mateid = info.get('MATEID', '')
            sv_id = make_sv_id(sample_id, caller, fs[2], chrom1, pos1, chrom2, pos2, svtype)
            normal_filter = normal_filter_status(tumor_support, normal_support, min_normal_support)
            if mode != 'tumor_normal':
                normal_filter = 'NO_MATCHED_NORMAL'

            rows.append({
                'SAMPLE_ID': sample_id,
                'CALLER': caller,
                'SV_ID': sv_id,
                'ID': fs[2],
                'SVTYPE': svtype,
                'CHROM1': chrom1,
                'POS1': pos1,
                'STRAND1': strand1,
                'CHROM2': chrom2,
                'POS2': pos2,
                'STRAND2': strand2,
                'ORIENTATION': orientation,
                'BND_PATTERN': bnd_pattern,
                'SVLEN': svlen,
                'QUAL': qual,
                'FILTER': fs[6],
                'PRECISE': precise,
                'CIPOS': info.get('CIPOS', ''),
                'CIEND': info.get('CIEND', ''),
                'EVENT': event,
                'MATEID': mateid,
                'REF': ref,
                'ALT': alt,
                'SPLIT_READS': tumor_sr,
                'PAIRED_READS': tumor_pr,
                'SUPPORT_READS': tumor_support,
                'ASSEMBLY_SUPPORT': tumor_assembly,
                'TUMOR_ASSEMBLY_SUPPORT': tumor_assembly,
                'NORMAL_ASSEMBLY_SUPPORT': normal_assembly,
                'TUMOR_SPLIT_READS': tumor_sr,
                'TUMOR_PAIRED_READS': tumor_pr,
                'TUMOR_SUPPORT_READS': tumor_support,
                'NORMAL_SPLIT_READS': normal_sr,
                'NORMAL_PAIRED_READS': normal_pr,
                'NORMAL_SUPPORT_READS': normal_support,
                'NORMAL_SUPPORT_FLAG': normal_filter,
                'SOMATIC_FILTER': normal_filter,
                'TUMOR_SAMPLE_COL': tumor_sample_col,
                'NORMAL_SAMPLE_COL': normal_sample_col,
                'RAW_INFO': fs[7]
            })

    if len(rows) == 0:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df = remove_bnd_mates(df)
    return df


def remove_bnd_mates(df):
    if df.shape[0] == 0 or 'MATEID' not in df.columns:
        return df
    keep = []
    seen = set()
    ids = set(df['SV_ID'].astype(str).tolist())
    for idx, row in df.iterrows():
        sv_id = str(row.get('SV_ID', ''))
        mate = str(row.get('MATEID', ''))
        if mate and mate in ids:
            key = '|'.join(sorted([sv_id, mate]))
            if key in seen:
                continue
            seen.add(key)
        keep.append(idx)
    return df.loc[keep].reset_index(drop=True)