# Tumor SV Productized Pipeline v3

This project is a product-style structural variant (SV) integration/reporting framework for tumor NGS projects. It does **not** try to re-implement a full SV caller from BAM. Instead, it standardizes Manta/Delly/GRIDSS VCF outputs and integrates annotation, evidence, QC, artifact filtering, RNA fusion support, CNV support, and validation.

## Main workflow

```text
Manta / Delly / GRIDSS VCF
  -> caller-specific evidence parsing
  -> tumor/normal support parsing
  -> gene/exon/event annotation
  -> multi-caller evidence merge
  -> RNA fusion support integration
  -> CNV support integration
  -> PON / blacklist / low-mappability / segdup filtering
  -> QC gate
  -> final report status
  -> validation against truth SV table
```

## Key product-style features

- Caller-specific parsing:
  - Manta: PR/SR
  - Delly: DV/RV/DR/RR
  - GRIDSS: SR/RP/AS/RAS basic support
- Tumor-normal filtering:
  - tumor support and matched-normal support are parsed separately.
  - normal-supported calls are filtered or downgraded.
- BND interpretation:
  - mate breakend, strand/orientation, BND pattern and MATEID are retained.
  - current version keeps DNA orientation and RNA support evidence; full 5'/3' protein-level interpretation still requires transcript-specific databases.
- Annotation:
  - gene-level and exon-level annotation are supported.
  - optional known/actionable SV databases can provide evidence level, cancer-type match, frame status, fusion direction, and kinase/domain-retention tags.
- Evidence integration:
  - Manta/Delly/GRIDSS calls are merged by breakpoint-level and gene-pair-level evidence.
  - CNVkit results are used as CNV_SUPPORT, not as ordinary SV caller results.
  - RNA fusion results can support DNA BND/rearrangement events.
- Artifact control:
  - PON recurrent artifact database.
  - blacklist, low-mappability, and segmental-duplication BED filtering with configurable breakpoint window.
- QC gate:
  - sample QC PASS/WARN/FAIL affects final report status.
- Final report states:
  - REPORTABLE
  - REVIEW
  - LOW_CONFIDENCE
  - FILTERED
  - QC_FAILED
  - NOT_REPORTABLE
- Validation:
  - reportable and candidate detection are separated.
  - event-level, gene-pair-level, and breakpoint-level matching are supported.
  - grouped outputs include SV type, size bin, sample type, tumor purity bin, truth method, batch, caller count, and detectability.
  - LoD-style detection-rate tables and repeatability/reproducibility summaries are generated when the truth table contains the needed fields.

## Important optional inputs

```text
--gene-bed                 gene BED: chrom start end gene
--exon-bed                 exon BED: chrom start end gene;exon;transcript [score strand]
--target-bed               capture/target BED
--known-sv-db              known SV/fusion event TSV
--actionable-sv-db         actionable SV TSV
--kinase-domain-db         optional kinase/domain-retention TSV
--pon-sv-db                recurrent artifact/PON TSV
--blacklist-bed            blacklist BED
--low-mappability-bed      low mappability BED
--segdup-bed               segmental duplication BED
--truth-sv                 truth set for validation
```

## Expected sample sheet fields

Required:

```text
sample_id
```

Useful optional fields:

```text
patient_id
sample_type
cancer_type
tumor_purity
tumor_bam
normal_bam
bam
manta_vcf
delly_vcf
gridss_vcf
rna_fusion_file
cnv_file
```

If caller VCF files are provided, the pipeline can skip running caller tools and directly parse those files.

## Known/actionable SV database fields

The known/actionable TSV can include any subset of these columns:

```text
event_name
gene_pair
gene_pair_as_given
cancer_type
actionable
evidence_level
frame_status
kinase_domain_retained
fusion_direction
```

## Truth SV table fields for validation

Recommended fields:

```text
sample_id
truth_status
truth_event_name
truth_svtype
truth_gene1
truth_gene2
truth_gene_pair
truth_chrom1
truth_pos1
truth_chrom2
truth_pos2
truth_svlen
truth_method
sample_type
tumor_purity
dilution_level
truth_vaf
replicate_group
replicate_id
batch
```

## Demo

```bash
cd sv_modified
python examples/sv_demo.py
```

## Scope and limitations

This version is suitable as a productized learning/interview project. It captures the core logic needed for tumor SV result interpretation: evidence standardization, somatic filtering, multi-caller merge, RNA/CNV support, artifact filtering, QC gate, report status, and validation.

It is still not a regulated clinical product by itself. Clinical deployment would require locked databases, validated thresholds, full transcript-level functional interpretation, traceable reference/resource versions, and formal analytical validation on real samples.
