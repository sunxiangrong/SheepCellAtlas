# Xinong input reconstruction

This note records how the key deconvolution input files on `xinong` were inferred from the existing sheep GTEx workflow.

## 1. sample_ind_tis.tsv

Generated file:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv`

Upstream source:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/ind_tis_sample_melt40.tsv`

Observed raw rows in `ind_tis_sample_melt40.tsv`:

```tsv
GS12    Heart   XZ12
WW13    Heart   XZ13
GW133   Heart   XZ133
```

Column meaning inferred from the old eQTL scripts:
- column 1: `individual_raw`
- column 2: `tissue`
- column 3: `sample`

Evidence:
- Old script `02.prepare.sh` (`<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/bak/v1.min40_split/02.prepare.sh`) uses:

```bash
grep -w $tis ../ind_tis_sample_melt40.tsv | awk '{print $1"_"$2"\t"$3}' > ${tis}/${tis}.list
cut -f1 ${tis}/${tis}.list > ${tis}/${tis}.samplelist
```

That means the workflow used:
- `individual = individual_raw + "_" + tissue`
- `sample = third column`

Generated standard file format:

```tsv
sample    individual    tissue
XZ12      GS12_Heart    Heart
XZ13      WW13_Heart    Heart
XZ133     GW133_Heart   Heart
```

Generation command used on `xinong`:

```bash
src=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/ind_tis_sample_melt40.tsv
out=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv
awk 'BEGIN{OFS="\t"; print "sample","individual","tissue"} {print $3,$1"_"$2,$2}' "$src" > "$out"
```

Result summary:
- rows including header: `8877`
- first output rows:

```tsv
sample    individual    tissue
XZ12      GS12_Heart    Heart
XZ13      WW13_Heart    Heart
XZ133     GW133_Heart   Heart
```

## 2. Expression naming logic

Evidence from existing phenotype BED files:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v10.sex_specific/Blood/phenotypes/Blood.All.expression.bed.gz`

Observed sample columns include:
- `SAMEA103992880_Blood`
- `SAMN03940439_Blood`

This confirms the old workflow used `participant_or_sample_id + "_" + tissue` as the final sample key in expression files.

## 3. Single-cell RDS currently confirmed on xinong

Confirmed files:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/sc/ourdata.rds`
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/sc/publicdata.rds`

Evidence from the old merge script:
- `hebing.R` (`<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/sc/hebing.R`)

That script intends to generate:
- `ourpublicdata.rds`
- `ourpublicdata_filtered.rds`

but only `ourdata.rds` and `publicdata.rds` are currently present in the inspected directory.

## 4. bulk-to-sc mapping

In the old sheep eQTL workflow on `xinong`, bulk-to-sc mapping does not appear to be stored as one canonical standalone file.

Instead:
- bulk tissues are encoded in sample names and tissue directories
- single-cell reference selection seems to have been handled separately during downstream analysis

For the new ieQTL/deconvolution workflow, a dedicated mapping table is recommended.
