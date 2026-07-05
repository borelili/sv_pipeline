#!/usr/bin/env python3
# -*- coding: utf-8 -*-


import os
import pandas as pd
from svUtils import io_utils


def load_bed(path, name_col=3):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame(columns=['chrom', 'start', 'end', 'name'])
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line == '' or line.startswith('#'):
                continue
            fs = line.split('\t')
            if len(fs) < 3:
                continue
            name = ''
            if len(fs) > name_col:
                name = fs[name_col]
            elif len(fs) > 3:
                name = fs[3]
            rows.append({'chrom': fs[0], 'start': int(float(fs[1])), 'end': int(float(fs[2])), 'name': name})
    return pd.DataFrame(rows)


def load_exon_bed(path):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame(columns=['chrom', 'start', 'end', 'gene', 'exon', 'transcript', 'strand'])
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line == '' or line.startswith('#'):
                continue
            fs = line.split('\t')
            if len(fs) < 4:
                continue
            name = fs[3]
            gene = name
            exon = ''
            transcript = ''
            strand = fs[5] if len(fs) > 5 else ''
            parts = name.replace('|', ';').replace(',', ';').split(';')
            if len(parts) >= 1:
                gene = parts[0]
            if len(parts) >= 2:
                exon = parts[1]
            if len(parts) >= 3:
                transcript = parts[2]
            rows.append({
                'chrom': fs[0], 'start': int(float(fs[1])), 'end': int(float(fs[2])),
                'gene': gene, 'exon': exon, 'transcript': transcript, 'strand': strand,
                'name': name
            })
    return pd.DataFrame(rows)


def load_event_db(path):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame()
    return pd.read_csv(path, sep='\t', dtype=str).fillna('')


def lower_cols(df):
    return {c.lower(): c for c in df.columns}


def overlap_names(bed_df, chrom, start, end):
    if bed_df is None or bed_df.shape[0] == 0:
        return []
    try:
        start = int(float(start))
        end = int(float(end))
    except Exception:
        return []
    if end < start:
        start, end = end, start
    sub = bed_df[(bed_df['chrom'].astype(str) == str(chrom)) &
                 (bed_df['start'] < end) &
                 (bed_df['end'] >= start)]
    col = 'name' if 'name' in sub.columns else sub.columns[-1]
    return sorted(set([x for x in sub[col].astype(str).tolist() if x != '']))


def point_names(bed_df, chrom, pos, window=1):
    try:
        pos = int(float(pos))
    except Exception:
        return []
    return overlap_names(bed_df, chrom, pos - window, pos + window)


def point_exons(exon_df, chrom, pos, window=5):
    if exon_df is None or exon_df.shape[0] == 0:
        return []
    try:
        pos = int(float(pos))
    except Exception:
        return []
    sub = exon_df[(exon_df['chrom'].astype(str) == str(chrom)) & (exon_df['start'] <= pos + window) & (exon_df['end'] >= pos - window)]
    out = []
    for _, r in sub.iterrows():
        gene = str(r.get('gene', ''))
        exon = str(r.get('exon', ''))
        tx = str(r.get('transcript', ''))
        label = gene
        if exon:
            label += ':' + exon
        if tx:
            label += ':' + tx
        if label:
            out.append(label)
    return sorted(set(out))


def overlap_exons(exon_df, chrom, start, end):
    if exon_df is None or exon_df.shape[0] == 0:
        return []
    try:
        start = int(float(start)); end = int(float(end))
    except Exception:
        return []
    if end < start:
        start, end = end, start
    sub = exon_df[(exon_df['chrom'].astype(str) == str(chrom)) & (exon_df['start'] < end) & (exon_df['end'] >= start)]
    out = []
    for _, r in sub.iterrows():
        gene = str(r.get('gene', ''))
        exon = str(r.get('exon', ''))
        tx = str(r.get('transcript', ''))
        label = gene
        if exon:
            label += ':' + exon
        if tx:
            label += ':' + tx
        if label:
            out.append(label)
    return sorted(set(out))


def yes_no(value):
    return 'YES' if value else 'NO'


def first_gene(value):
    value = str(value)
    if value == '':
        return ''
    return value.split(',')[0]


def normalize_pair(g1, g2):
    g1 = first_gene(g1)
    g2 = first_gene(g2)
    if g1 == '' and g2 == '':
        return ''
    if g1 == '' or g2 == '':
        return g1 or g2
    return '--'.join(sorted([g1, g2]))


def pair_as_given(g1, g2):
    g1 = first_gene(g1)
    g2 = first_gene(g2)
    if g1 == '' or g2 == '':
        return normalize_pair(g1, g2)
    return g1 + '--' + g2


def infer_sv_effect(row):
    svtype = str(row.get('SVTYPE', ''))
    gene1 = str(row.get('GENE1', ''))
    gene2 = str(row.get('GENE2', ''))
    genes = str(row.get('GENES_OVERLAPPED', ''))
    left_exon = str(row.get('LEFT_EXON', ''))
    right_exon = str(row.get('RIGHT_EXON', ''))
    exon_overlap = str(row.get('EXONS_OVERLAPPED', ''))

    if svtype == 'BND':
        if gene1 != '' and gene2 != '' and first_gene(gene1) != first_gene(gene2):
            return 'possible_gene_fusion_or_translocation'
        return 'breakend_rearrangement'
    if svtype == 'INV':
        if gene1 != '' or gene2 != '' or genes != '':
            return 'inversion_affecting_gene_or_region'
        return 'inversion'
    if svtype == 'DEL':
        if exon_overlap or left_exon or right_exon:
            return 'exon_or_gene_deletion'
        if genes != '' or gene1 != '' or gene2 != '':
            return 'deletion_affecting_gene_or_region'
        return 'deletion'
    if svtype == 'DUP':
        if exon_overlap or left_exon or right_exon:
            return 'exon_or_gene_duplication'
        if genes != '' or gene1 != '' or gene2 != '':
            return 'duplication_or_amplification_affecting_gene_or_region'
        return 'duplication_or_amplification'
    if svtype == 'INS':
        if gene1 != '':
            return 'insertion_near_gene'
        return 'insertion'
    return 'structural_variant'


def event_name_from_row(row):
    svtype = str(row.get('SVTYPE', ''))
    gp_given = str(row.get('GENE_PAIR_AS_GIVEN', ''))
    gp = str(row.get('GENE_PAIR', ''))
    genes = str(row.get('GENES_OVERLAPPED', ''))
    exon_overlap = str(row.get('EXONS_OVERLAPPED', ''))
    if gp_given and svtype == 'BND':
        return gp_given + ' rearrangement'
    if gp and svtype == 'BND':
        return gp + ' rearrangement'
    if exon_overlap:
        return first_gene(exon_overlap) + ' ' + svtype
    if genes:
        return first_gene(genes) + ' ' + svtype
    if gp:
        return gp + ' ' + svtype
    return '%s:%s-%s:%s %s' % (row.get('CHROM1', ''), row.get('POS1', ''), row.get('CHROM2', ''), row.get('POS2', ''), svtype)


def cancer_type_matches(db_value, cancer_type):
    db_value = str(db_value).strip()
    cancer_type = str(cancer_type).strip()
    if cancer_type == '':
        return 'UNKNOWN'
    if db_value == '':
        return 'NOT_EVALUATED'
    allowed = [x.strip().lower() for x in db_value.replace('|', ';').replace(',', ';').split(';') if x.strip()]
    if 'pan-cancer' in allowed or 'all' in allowed or 'any' in allowed:
        return 'YES'
    return 'YES' if cancer_type.lower() in allowed else 'NO'


def query_event_db(row, event_db, cancer_type=''):
    if event_db is None or event_db.shape[0] == 0:
        return {'hit': 'NO', 'actionable': 'NO', 'evidence': '', 'cancer_type_match': 'UNKNOWN', 'frame_status': '', 'kinase_domain_retained': '', 'fusion_direction': ''}
    lower = lower_cols(event_db)
    event_col = lower.get('event_name', '')
    pair_col = lower.get('gene_pair', '')
    pair_given_col = lower.get('gene_pair_as_given', '')
    cancer_col = lower.get('cancer_type', '')
    action_col = lower.get('actionable', '')
    evidence_col = lower.get('evidence_level', '')
    frame_col = lower.get('frame_status', '')
    kinase_col = lower.get('kinase_domain_retained', '')
    direction_col = lower.get('fusion_direction', '')

    event = str(row.get('EVENT_NAME', ''))
    pair = str(row.get('GENE_PAIR', ''))
    pair_given = str(row.get('GENE_PAIR_AS_GIVEN', ''))
    hits = pd.DataFrame()
    if event_col:
        hits = event_db[event_db[event_col].astype(str) == event]
    if hits.shape[0] == 0 and pair_given_col and pair_given:
        hits = event_db[event_db[pair_given_col].astype(str) == pair_given]
    if hits.shape[0] == 0 and pair_col and pair:
        hits = event_db[event_db[pair_col].astype(str) == pair]
    if hits.shape[0] == 0:
        return {'hit': 'NO', 'actionable': 'NO', 'evidence': '', 'cancer_type_match': 'UNKNOWN', 'frame_status': '', 'kinase_domain_retained': '', 'fusion_direction': ''}
    hit = hits.iloc[0]
    action = str(hit.get(action_col, 'YES')) if action_col else 'YES'
    evidence = str(hit.get(evidence_col, '')) if evidence_col else ''
    cancer_match = cancer_type_matches(str(hit.get(cancer_col, '')) if cancer_col else '', cancer_type)
    frame = str(hit.get(frame_col, '')) if frame_col else ''
    kinase = str(hit.get(kinase_col, '')) if kinase_col else ''
    direction = str(hit.get(direction_col, '')) if direction_col else ''
    return {'hit': 'YES', 'actionable': action if action else 'YES', 'evidence': evidence, 'cancer_type_match': cancer_match, 'frame_status': frame, 'kinase_domain_retained': kinase, 'fusion_direction': direction}


def load_kinase_domain_db(path):
    if path is None or path == '' or not os.path.exists(path):
        return pd.DataFrame()
    return pd.read_csv(path, sep='\t', dtype=str).fillna('')


def kinase_domain_status(row, kinase_db):
    db_value = str(row.get('KINASE_DOMAIN_RETAINED_DB', ''))
    if db_value:
        return db_value
    if kinase_db is None or kinase_db.shape[0] == 0:
        return 'NOT_EVALUATED'
    gene = first_gene(row.get('RIGHT_GENE', '')) or first_gene(row.get('GENE2', ''))
    if gene == '':
        return 'NOT_EVALUATED'
    cols = lower_cols(kinase_db)
    gene_col = cols.get('gene', '')
    if gene_col == '':
        return 'NOT_EVALUATED'
    hit = kinase_db[kinase_db[gene_col].astype(str) == gene]
    if hit.shape[0] == 0:
        return 'NOT_EVALUATED'
    exon_col = cols.get('required_exons', '') or cols.get('domain_exons', '')
    right_exon = str(row.get('RIGHT_EXON', ''))
    if exon_col and right_exon:
        required = str(hit.iloc[0].get(exon_col, ''))
        exon_label = right_exon.split(':')[1] if ':' in right_exon else right_exon
        req = [x.strip() for x in required.replace(',', ';').split(';') if x.strip()]
        if exon_label in req:
            return 'YES'
        return 'REVIEW'
    return 'REVIEW'


def functional_fusion_status(row):
    svtype = str(row.get('SVTYPE', ''))
    if svtype != 'BND':
        return 'NOT_APPLICABLE'
    if str(row.get('RNA_SUPPORT', 'NO')) == 'YES':
        return 'RNA_SUPPORTED'
    if str(row.get('FRAME_STATUS', '')) in ['INFRAME', 'IN_FRAME']:
        return 'PREDICTED_INFRAME'
    if str(row.get('FUSION_DIRECTION_DB', '')):
        return 'DB_DIRECTION_AVAILABLE'
    if str(row.get('ORIENTATION', '')):
        return 'DNA_ORIENTATION_ONLY'
    return 'UNKNOWN'


def annotate_sv_table(sv_df, gene_bed=None, target_bed=None, cancer_gene_list=None, target_gene_list=None, known_sv_db=None, actionable_sv_db=None, cancer_type='', exon_bed=None, kinase_domain_db=None):
    df = sv_df.copy().fillna('')

    gene_df = load_bed(gene_bed) if gene_bed else pd.DataFrame(columns=['chrom', 'start', 'end', 'name'])
    target_df = load_bed(target_bed) if target_bed else pd.DataFrame(columns=['chrom', 'start', 'end', 'name'])
    exon_df = load_exon_bed(exon_bed) if exon_bed else pd.DataFrame(columns=['chrom','start','end','gene','exon','transcript','strand','name'])
    kinase_db = load_kinase_domain_db(kinase_domain_db)
    cancer_genes = io_utils.read_list_file(cancer_gene_list)
    target_genes = io_utils.read_list_file(target_gene_list)
    known_db = load_event_db(known_sv_db)
    actionable_db = load_event_db(actionable_sv_db)

    rows = []
    for _, row in df.iterrows():
        chrom1 = row.get('CHROM1', '')
        pos1 = row.get('POS1', '')
        chrom2 = row.get('CHROM2', '')
        pos2 = row.get('POS2', '')
        svtype = row.get('SVTYPE', '')

        g1 = point_names(gene_df, chrom1, pos1, window=1000)
        g2 = point_names(gene_df, chrom2, pos2, window=1000)
        genes_overlap = []
        if str(chrom1) == str(chrom2) and svtype in ['DEL', 'DUP', 'INV', 'CNV']:
            genes_overlap = overlap_names(gene_df, chrom1, pos1, pos2)

        left_exons = point_exons(exon_df, chrom1, pos1)
        right_exons = point_exons(exon_df, chrom2, pos2)
        exons_overlap = []
        if str(chrom1) == str(chrom2) and svtype in ['DEL', 'DUP', 'INV', 'CNV']:
            exons_overlap = overlap_exons(exon_df, chrom1, pos1, pos2)

        target_b1 = len(point_names(target_df, chrom1, pos1, window=1)) > 0 if target_bed else False
        target_b2 = len(point_names(target_df, chrom2, pos2, window=1)) > 0 if target_bed else False
        target_hits = []
        if target_bed:
            if str(chrom1) == str(chrom2):
                target_hits = overlap_names(target_df, chrom1, pos1, pos2)
            else:
                target_hits = point_names(target_df, chrom1, pos1, window=1) + point_names(target_df, chrom2, pos2, window=1)

        all_genes = set(g1 + g2 + genes_overlap)
        cancer_hit = sorted(all_genes.intersection(cancer_genes))
        target_gene_hit = sorted(all_genes.intersection(target_genes))

        row2 = row.to_dict()
        row2['GENE1'] = ','.join(g1)
        row2['GENE2'] = ','.join(g2)
        row2['LEFT_GENE'] = ','.join(g1)
        row2['RIGHT_GENE'] = ','.join(g2)
        row2['LEFT_EXON'] = ','.join(left_exons)
        row2['RIGHT_EXON'] = ','.join(right_exons)
        row2['EXONS_OVERLAPPED'] = ','.join(exons_overlap)
        row2['GENES_OVERLAPPED'] = ','.join(genes_overlap)
        row2['GENE_PAIR'] = normalize_pair(row2['GENE1'], row2['GENE2'])
        row2['GENE_PAIR_AS_GIVEN'] = pair_as_given(row2['GENE1'], row2['GENE2'])
        row2['BREAKPOINT1_IN_TARGET'] = yes_no(target_b1)
        row2['BREAKPOINT2_IN_TARGET'] = yes_no(target_b2)
        row2['IN_TARGET_REGION'] = yes_no(len(target_hits) > 0)
        if target_bed:
            if target_b1 and target_b2:
                row2['SV_DETECTABILITY'] = 'BOTH_BREAKPOINTS_IN_TARGET'
            elif target_b1 or target_b2:
                row2['SV_DETECTABILITY'] = 'ONE_BREAKPOINT_IN_TARGET'
            else:
                row2['SV_DETECTABILITY'] = 'NO_BREAKPOINT_IN_TARGET'
        else:
            row2['SV_DETECTABILITY'] = 'TARGET_BED_NOT_PROVIDED'
        row2['CANCER_GENE_HIT'] = ','.join(cancer_hit)
        row2['TARGET_GENE_HIT'] = ','.join(target_gene_hit)
        row2['SV_EFFECT'] = infer_sv_effect(row2)
        row2['EVENT_NAME'] = event_name_from_row(row2)

        row_cancer_type = row2.get('CANCER_TYPE', cancer_type)
        known_info = query_event_db(row2, known_db, row_cancer_type)
        action_info = query_event_db(row2, actionable_db, row_cancer_type)
        row2['KNOWN_EVENT'] = known_info['hit']
        row2['ACTIONABLE'] = 'YES' if known_info['actionable'].upper() == 'YES' or action_info['hit'] == 'YES' or action_info['actionable'].upper() == 'YES' else 'NO'
        row2['CLINICAL_EVIDENCE'] = action_info['evidence'] or known_info['evidence']
        row2['CANCER_TYPE_MATCH'] = action_info['cancer_type_match'] if action_info['hit'] == 'YES' else known_info['cancer_type_match']
        row2['FRAME_STATUS'] = action_info['frame_status'] or known_info['frame_status'] or row2.get('FRAME_STATUS', '')
        row2['KINASE_DOMAIN_RETAINED_DB'] = action_info['kinase_domain_retained'] or known_info['kinase_domain_retained']
        row2['KINASE_DOMAIN_RETAINED'] = kinase_domain_status(row2, kinase_db)
        row2['FUSION_DIRECTION_DB'] = action_info['fusion_direction'] or known_info['fusion_direction']
        row2['FUNCTIONAL_FUSION_STATUS'] = functional_fusion_status(row2)
        rows.append(row2)

    return pd.DataFrame(rows)
