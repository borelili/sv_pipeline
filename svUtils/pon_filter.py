#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
from svUtils import annotation


def to_int(value, default=0):
    try:
        if value == '' or pd.isna(value):
            return default
        return int(float(value))
    except Exception:
        return default


def normalize_pair(value):
    value = str(value)
    if value == '':
        return ''
    value = value.replace('::', '--').replace('__', '--')
    if '--' in value:
        parts = [x for x in value.split('--') if x]
    elif '-' in value:
        parts = [x for x in value.split('-') if x]
    else:
        return value
    if len(parts) != 2:
        return value
    return '--'.join(sorted(parts))


def load_pon_table(path):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame()
    df = pd.read_csv(path, sep='\t', dtype=str).fillna('')
    cols = {c.lower(): c for c in df.columns}
    if 'gene_pair' in cols:
        df['__GENE_PAIR'] = [normalize_pair(x) for x in df[cols['gene_pair']].tolist()]
    if 'event_name' in cols:
        df['__EVENT_NAME'] = df[cols['event_name']].astype(str)
    for left, right in [('chrom1', 'pos1'), ('chrom2', 'pos2')]:
        if left in cols and right in cols:
            df['__' + left.upper()] = df[cols[left]].astype(str)
            df['__' + right.upper()] = df[cols[right]].apply(lambda x: to_int(x, -1))
    return df


def get_occurrence(row):
    for c in ['occurrence', 'pon_occurrence', 'n_samples', 'sample_count', 'count']:
        if c in [x.lower() for x in row.index]:
            real = [x for x in row.index if x.lower() == c][0]
            return to_int(row.get(real, 0), 0)
    return 1


def bed_point_hit(bed_df, chrom, pos, window=1):
    if bed_df is None or bed_df.shape[0] == 0:
        return False
    try:
        pos = int(float(pos))
    except Exception:
        return False
    names = annotation.overlap_names(bed_df, chrom, pos - window, pos + window)
    return len(names) > 0


def coordinate_pon_hit(pon_df, row, window, occurrence_threshold):
    if pon_df is None or pon_df.shape[0] == 0:
        return False, ''
    required = ['__CHROM1', '__POS1']
    if not all([c in pon_df.columns for c in required]):
        return False, ''
    chrom1 = str(row.get('CHROM1', ''))
    chrom2 = str(row.get('CHROM2', ''))
    pos1 = to_int(row.get('POS1', 0), -999999999)
    pos2 = to_int(row.get('POS2', 0), -999999999)
    best_occ = 0
    for _, p in pon_df.iterrows():
        pchrom1 = str(p.get('__CHROM1', ''))
        ppos1 = to_int(p.get('__POS1', 0), -1)
        pchrom2 = str(p.get('__CHROM2', '')) if '__CHROM2' in pon_df.columns else ''
        ppos2 = to_int(p.get('__POS2', 0), -1) if '__POS2' in pon_df.columns else -1
        direct = chrom1 == pchrom1 and abs(pos1 - ppos1) <= window
        if pchrom2 and chrom2:
            direct = direct and chrom2 == pchrom2 and abs(pos2 - ppos2) <= window
            swapped = chrom1 == pchrom2 and chrom2 == pchrom1 and abs(pos1 - ppos2) <= window and abs(pos2 - ppos1) <= window
        else:
            swapped = False
        if direct or swapped:
            occ = get_occurrence(p)
            best_occ = max(best_occ, occ)
    if best_occ >= occurrence_threshold:
        return True, str(best_occ)
    if best_occ > 0:
        return False, str(best_occ)
    return False, ''


def apply_artifact_filters(sv_df, pon_sv_db=None, blacklist_bed=None, low_mappability_bed=None, segdup_bed=None, artifact_window=50, pon_occurrence_threshold=2):
    df = sv_df.copy().fillna('')
    pon_df = load_pon_table(pon_sv_db)
    blacklist = annotation.load_bed(blacklist_bed) if blacklist_bed else pd.DataFrame(columns=['chrom','start','end','name'])
    lowmap = annotation.load_bed(low_mappability_bed) if low_mappability_bed else pd.DataFrame(columns=['chrom','start','end','name'])
    segdup = annotation.load_bed(segdup_bed) if segdup_bed else pd.DataFrame(columns=['chrom','start','end','name'])

    pon_pairs = set(pon_df.get('__GENE_PAIR', pd.Series([], dtype=str)).astype(str).tolist()) if pon_df.shape[0] > 0 else set()
    pon_events = set(pon_df.get('__EVENT_NAME', pd.Series([], dtype=str)).astype(str).tolist()) if pon_df.shape[0] > 0 else set()

    pon_hit = []
    pon_occ = []
    pon_match_type = []
    blacklist_hit = []
    lowmap_hit = []
    segdup_hit = []
    reasons = []

    for _, row in df.iterrows():
        gp = normalize_pair(row.get('GENE_PAIR', ''))
        event_name = str(row.get('EVENT_NAME', ''))
        hit = False
        occ = ''
        match_type = ''
        if gp and gp in pon_pairs:
            sub = pon_df[pon_df.get('__GENE_PAIR', '') == gp]
            max_occ = max([get_occurrence(r) for _, r in sub.iterrows()]) if sub.shape[0] > 0 else 1
            occ = str(max_occ)
            if max_occ >= pon_occurrence_threshold:
                hit = True
                match_type = 'GENE_PAIR'
        if event_name and event_name in pon_events:
            sub = pon_df[pon_df.get('__EVENT_NAME', '') == event_name]
            max_occ = max([get_occurrence(r) for _, r in sub.iterrows()]) if sub.shape[0] > 0 else 1
            occ = str(max_occ)
            if max_occ >= pon_occurrence_threshold:
                hit = True
                match_type = 'EVENT_NAME'
        coord_hit, coord_occ = coordinate_pon_hit(pon_df, row, artifact_window, pon_occurrence_threshold)
        if coord_hit:
            hit = True
            occ = coord_occ
            match_type = 'BREAKPOINT_WINDOW'
        elif coord_occ and not occ:
            occ = coord_occ

        b1 = bed_point_hit(blacklist, row.get('CHROM1', ''), row.get('POS1', ''), artifact_window)
        b2 = bed_point_hit(blacklist, row.get('CHROM2', ''), row.get('POS2', ''), artifact_window)
        l1 = bed_point_hit(lowmap, row.get('CHROM1', ''), row.get('POS1', ''), artifact_window)
        l2 = bed_point_hit(lowmap, row.get('CHROM2', ''), row.get('POS2', ''), artifact_window)
        s1 = bed_point_hit(segdup, row.get('CHROM1', ''), row.get('POS1', ''), artifact_window)
        s2 = bed_point_hit(segdup, row.get('CHROM2', ''), row.get('POS2', ''), artifact_window)

        r = []
        if hit:
            r.append('PON_RECURRENT_ARTIFACT')
        elif occ:
            r.append('PON_LOW_OCCURRENCE_REVIEW')
        if b1 or b2:
            r.append('BLACKLIST_BREAKPOINT')
        if l1 or l2:
            r.append('LOW_MAPPABILITY_BREAKPOINT')
        if s1 or s2:
            r.append('SEGDUP_BREAKPOINT')

        pon_hit.append('YES' if hit else 'NO')
        pon_occ.append(occ)
        pon_match_type.append(match_type)
        blacklist_hit.append('YES' if b1 or b2 else 'NO')
        lowmap_hit.append('YES' if l1 or l2 else 'NO')
        segdup_hit.append('YES' if s1 or s2 else 'NO')
        reasons.append(';'.join(r))

    df['PON_HIT'] = pon_hit
    df['PON_OCCURRENCE'] = pon_occ
    df['PON_MATCH_TYPE'] = pon_match_type
    df['BLACKLIST_HIT'] = blacklist_hit
    df['LOW_MAPPABILITY_FLAG'] = lowmap_hit
    df['SEGDUP_FLAG'] = segdup_hit
    df['ARTIFACT_REASON'] = reasons
    return df
