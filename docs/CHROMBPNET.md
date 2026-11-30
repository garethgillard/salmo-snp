# salmo-chrombpnet: starting brief (2026-11-21)

This brief starts a new repository and a new chat on Orion, NMBU's HPC cluster. Copy it into the new repository as
`AGENTS.md`, and add a `CLAUDE.md` containing the single line `@AGENTS.md`, as salmo-snp does. It holds everything
known when the work started: the goal, the decisions made, the data and where it is, the plan, and what to hand back
to salmo-snp. Keep it up to date as the work goes on: this file is the project's memory, because a new chat knows
nothing else.

Owner: NMBU. Maintainer and decision-maker: Gareth Gillard (G). Main project:
[garethgillard/salmo-snp](https://github.com/garethgillard/salmo-snp), which scores salmon SNPs and runs the web
portal. This repository only makes the scores; salmo-snp shows them.

## Goal

Score every public Atlantic salmon SNP (assembly Ssal_v3.1) for its predicted effect on chromatin accessibility in
each of the 27 AQUA-FAANG conditions. The scores come from ChromBPNet models, one per condition, trained on the
AQUA-FAANG ATAC-seq. salmo-snp then shows them as a variant-score layer (its ROADMAP I15 and I16). They feed SNP chip
and panel design, fine-mapping priors and breeding work: they rank which SNPs are likely to change regulation, and in
which tissue.

Why ChromBPNet (G, 2026-11-21, after comparing it with retraining DeepFARM and with a CADD-like score):
- It models ATAC read counts at single-base resolution.
- It removes the Tn5 enzyme's sequence bias with a separate bias model, so a variant's effect reflects the TF binding
  sites it breaks rather than the enzyme.
- It is small, yet competitive with much larger models at predicting variant effects on accessibility, including
  caQTLs.
- Its contribution scores show which base of which motif a SNP hits.
- Models transfer poorly between cell types, so one model per condition is the right design, and AQUA-FAANG has 27.

Done means:
1. Each condition's model passes ChromBPNet's own QC on held-out chromosomes. Its bias model shows no TF motifs.
2. The scores enrich for caQTL lead SNPs and agree with allelic imbalance, measurably better than salmo-snp's current
   evidence (chromatin states and the JASPAR motif rule). Details are under "Evaluation" below.
3. The score files are handed back in salmo-snp's format, with a method note, a citation and a licence (see "What to
   hand back to salmo-snp").

Not part of this work:
- No breeder data is used here: no company genotypes and no GWAS results. Those stay with G.
- salmo-snp never runs TensorFlow. All scores are precomputed here and loaded as files.
- DeepFARM retraining and a CADD-like score come later. The CADD-like score may then use these scores as features.

## Decided (G, 2026-11-21)

- ChromBPNet first; retrained DeepFARM and a CADD-like score later.
- The work runs on Orion, in its own git repository, with its own chat. The data are on Orion.
- Assembly Ssal_v3.1 with chromosomes named "1" to "29" (Ensembl naming), the same as the AQUA-FAANG data and
  salmo-snp.
- ChromBPNet needs read alignments: BAM files, fragment files or tagAlign files. The salmobase bigWigs will not work.
  - nf-core's bigWigs are fragment coverage scaled to a million reads. Each fragment is spread over its whole length
    and the counts are no longer whole numbers.
  - ChromBPNet learns from the exact Tn5 cut sites (the read ends, shifted) and their integer counts. Its bias model
    and its profile output depend on both.
  - Its training commands accept only `-ibam`, `-ifrag` or `-itag`. A bigWig is only used as the observed data for its
    QC.
- Significance (G, 2026-11-29: "We need some indication of the significance of the difference", then "write the
  brief, and make sure you do it correctly like was done in the paper"): empirical p-values against a
  dinucleotide-shuffled null, made as Marderstein, Kundu et al. 2025 made them, with the same code. The request is
  the section "Significance: p-values against a shuffled null" below. Then (G, 2026-11-29: "go with your recommendations for 81 and 82"): salmo-snp shows the p-value
  of |logFC| and marks P < 0.01; the card and the score layers use the mean of the five fold models, with the
  geometric mean of their p-values; the benchmark keeps the held-out fold (salmo-snp DECISIONS #81, #82).

## Questions for G

Each has a recommendation. Ask G before acting on any of them, and record the answer here under Decided.

1. **Repository.** Recommended: `garethgillard/salmo-chrombpnet`, private until the results are checked. Later, the
   same licence as salmo-snp: PolyForm Noncommercial 1.0.0, copyright NMBU, with CLA.md. ChromBPNet and variant-scorer
   are MIT licensed, so they can be used.
2. **Bias models.** Recommended: one bias model per lab and protocol, each checked by its QC, rather than one for all
   data. The groups are:
   - BodyMap 2020 (NMBU);
   - the re-made gill libraries of 2026 (a new protocol);
   - DevMap (Roslin);
   - ImmunoMap (Aberdeen).

   If a group's own bias model fails QC, use the BodyMap one or a pretrained ENCODE ATAC bias model, and say so.
3. **Gill.** The 2026 gill libraries are weak: median TSS enrichment 1.3, against 1.8 to 3.8 in the other tissues.
   Recommended: train them, flag them, and drop a gill model that fails QC.
4. **Which variants to score.** Recommended: the 7,572,808 public sites in salmo-snp release 2026-11-20
   (`public_af.parquet`: biallelic SNPs of the 504-fish panel, MAF at least 0.01). EVA rs IDs could be added later.
   If the scoring speed measured in the pilot makes this too slow, score only the sites within 1 kb of a unified peak.
   The scored set must be stated, because salmo-snp shows variants outside it as "not scored".
5. **Turning 27 conditions into salmo-snp layers.** salmo-snp's score format holds one score per variant per layer.
   Recommended:
   - Hand back the full table (every condition's logFC, JSD and active-allele quantile).
   - Add one layer `chrombpnet` whose score is the largest |logFC| across the 27 conditions, averaged over folds.
   - Optionally add one layer per tissue.

   G decides which layers go into a release.
6. **Weights.** The scores are shown but don't count towards tiers until G sets a weight from the benchmark
   (salmo-snp DECISIONS #33).

## Biology decisions belong to G

Don't invent thresholds, cut-offs, condition groupings or trait links: ask G, then record the answer here. ChromBPNet's
own defaults are fine to use when stated, for example its bias threshold factor or its input and output lengths
(2114 and 1000 bp).

## Data

All of it should be on Orion. The AQUA-FAANG nf-core runs were made under `/mnt/project/Aqua-Faang/` (the paths in
salmobase's design files say so). Check what is still there before downloading anything.

### Genome

- **Sequence:** Ensembl Ssal_v3.1, soft-masked:
  `https://salmobase.org/datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz`.
  It is also in salmo-snp's genome download: `salmo-snp-genome-Ssal_v3.1.tar` in the GitHub release `data-2026-11-20`.
  - nf-core used "the Ensembl genome of each species". Check which file the BAMs were aligned to (their `@SQ`
    header).
  - Use only chromosomes "1" to "29" in the chromosome sizes file. Leave out the unplaced scaffolds and MT.
- **Duplicated genome:** salmon had a whole-genome duplication (Ss4R), and its paired chromosome arms are still
  similar. The LORe regions (late rediploidized) are near-identical between their two copies.
  - Short reads map poorly in LORe regions, and nf-core removed multi-mapping reads.
  - Homeologous arms can leak between training and test chromosomes; see "Folds" under the plan.
  - The data: salmo-snp release tables `synteny.parquet` (174 homeologous blocks: chrom, start, end, partner, aore,
    lore) and `lore.parquet` (16 regions).

### ATAC-seq: the 27 conditions

- **Processing:** nf-core/atacseq 1.2.1, bwa, paired-end.
- **BAM files:** one per replicate, named
  `results/bwa/mergedLibrary/<group>_R<n>.mLb.clN.sorted.bam`, where `<group>` is
  `AtlanticSalmon_ATAC_<condition>`. They are filtered already ("clN": duplicates, mitochondrial and blacklisted
  reads, multi-mappers and improper pairs removed); check the pipeline's documentation for the exact filters.
- **Merged BAMs:** `results/bwa/mergedReplicate/<group>.mRp.clN.sorted.bam` has all replicates of a condition.
- **Peaks:** MACS2 narrowPeak files with summits, per condition, in `results/bwa/mergedReplicate/macs/narrowPeak/`.
- **Expected folders**, mirroring salmobase's
  [nfcore folder](https://salmobase.org/datafiles/datasets/Aqua-Faang/nfcore/AtlanticSalmon/):
  - `nfcore/AtlanticSalmon/BodyMap/ATAC/<Tissue>/results/`
  - `nfcore/AtlanticSalmon/DevMap/ATAC/results/`
  - `nfcore/AtlanticSalmon/ImmunoMap/ATAC/results/`
- **BAMs on salmobase:** salmobase still has the BodyMap and DevMap BAMs (about 2.7 GB each), but not those of the
  ImmunoMap or the 2026 gill run.
- **Raw reads in ENA:** BodyMap PRJEB47408, DevMap PRJEB51854, ImmunoMap PRJEB50077. The 2026 gill reads are not in
  ENA yet. Their FASTQs were read from `/mnt/labfiles/LiceRESIST/coho_tissue_panel/atac/fastq/`.

The condition names are salmo-snp's, and so are the output column names. The read counts are of filtered reads, both
mates, with all of a condition's replicates merged, taken from salmobase's flagstat files. Divide by two for
fragments.

| Condition (salmo-snp) | Dataset, lab | Replicates to use | Filtered reads, all replicates merged |
|---|---|---|---|
| Brain_Immature_Female | BodyMap, NMBU | R1-R3 | 160 M |
| Brain_Immature_Male | BodyMap | R1-R3 | 177 M |
| Brain_Mature_Female | BodyMap | R1-R3 | 153 M |
| Brain_Mature_Male | BodyMap | R1-R3 | 151 M |
| Gonad_Immature_Female | BodyMap | R1-R3 | 138 M |
| Gonad_Immature_Male | BodyMap | R1-R3 | 116 M |
| Gonad_Mature_Female | BodyMap | R1-R3 | 138 M |
| Gonad_Mature_Male | BodyMap | R1-R3 | 126 M |
| Liver_Immature_Female | BodyMap | R1-R3 | 139 M |
| Liver_Immature_Male | BodyMap | R1-R3 | 141 M |
| Liver_Mature_Female | BodyMap | R1-R3 | 164 M |
| Liver_Mature_Male | BodyMap | R1-R3 | 133 M |
| Muscle_Immature_Female | BodyMap | R1-R3 | 121 M |
| Muscle_Immature_Male | BodyMap | R1-R3 | 117 M |
| Muscle_Mature_Female | BodyMap | R1-R3 | 133 M |
| Muscle_Mature_Male | BodyMap | R1-R3 | 158 M |
| Gill_Immature_Female | BodyMap gill, re-made 2026 | **R2, R3 only** | 100 M (all three) |
| Gill_Immature_Male | BodyMap gill 2026 | R1-R3 | 120 M |
| Gill_Mature_Male | BodyMap gill 2026 | **R3 only** | 96 M (all three) |
| HeadKidney_invivo_pbs | ImmunoMap, Aberdeen | R1-R6 (6 fish) | 238 M |
| HeadKidney_invivo_polyIC | ImmunoMap | R1-R6 | 251 M |
| HeadKidney_invivo_vibrio | ImmunoMap | R1-R6 | 220 M |
| LateBlastulation | DevMap, Roslin | R1-R3 (embryo pools) | 80 M |
| MidGastrulation | DevMap | R1-R3 | 86 M |
| EarlySomitogenesis | DevMap | R1-R3 | 64 M |
| MidSomitogenesis | DevMap | R1-R3 | 57 M |
| LateSomitogenesis | DevMap | R1-R3 | 52 M |

Notes on the table:
- **Gill replicates:** the replicates were chosen by quality (AQUA-FAANG README, note 2). The gill merged BAMs hold
  all replicates, so merge the chosen replicate BAMs yourself.
- **Not used:**
  - gill Mature Female, which has no usable library;
  - the original 2022 gill run, which was discarded;
  - the 18 in vitro head kidney leukocyte samples, 15 of which failed QC.
- **BodyMap fish:** 12 fish, AquaGen commercial strain, sampled in September 2020 (BioSamples SAMEA9253105 to
  SAMEA9253116). The replicate numbers are these fish: Immature Female R1-R3 = J8, J9, J10; Immature Male = J15, J16,
  J18; Mature Female = A14, A15, A24; Mature Male = A19, A20, A22. The gill libraries are from the same fish.
- **ImmunoMap fish:** juvenile parr. The replicate numbers are fish numbers, the same fish in the ImmunoMap's ATAC-,
  ChIP- and RNA-seq.
- **DevMap samples:** pools of embryos, so they cannot be used for allelic imbalance.
- **Description of all of it:** the [AQUA-FAANG README](https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html)
  on salmobase (updated 2026-11-20).
- **Citation:** Baudement M-O, Perojil Morata D, Gillard GB, ..., Kent MP, Lien S, Macqueen DJ. *Salmonids reveal
  principles of regulatory evolution following autotetraploidization.* bioRxiv 2025, doi:10.64898/2025.12.18.695160.

### Peaks, background and blacklist

- **Training peaks:** use the per-condition MACS2 narrowPeak files (they have summits in column 10, as ChromBPNet
  requires), with blacklisted regions removed. ChromBPNet's examples use relaxed peaks (its Preprocessing wiki says
  how). Calling them again from the merged BAMs is an option; compare the counts first.
- **Gill:** call the gill peaks again from only the chosen replicates.
- **Background regions:** make them with `chrombpnet prep nonpeaks` (GC-matched).
- **Blacklist:** the AQUA-FAANG blacklist (4,365 regions):
  `https://salmobase.org/datafiles/datasets/Aqua-Faang/blacklist/AtlanticSalmon_blacklist.bed`. It is also
  `blacklist.parquet` in the release.
- **Unified robust peaks v3:** 328,894 peaks, each with its ChromHMM state in every condition. salmo-snp scores with
  these; they are `chromatin.parquet` in the release. Use them for evaluation and for choosing variants, not for
  training.

### Variants to score

- `public_af.parquet` in salmo-snp release 2026-11-20 has the 7,572,808 sites, with columns chrom, start, end (= the
  1-based position), ref, alt, af and maf.
  - ref is the Ssal_v3.1 reference base, and salmo-snp joins on (chrom, position, ref, alt). Keep the alleles exactly
    as they are: variant-scorer's allele1 = ref and allele2 = alt, so a positive logFC means alt is more accessible.
- To get the release, download `salmo-snp-data-2026-11-20.tar` from the GitHub release `data-2026-11-20` of
  salmo-snp. salmo-snp's `tools/get_data.sh` does this through `gh api`. Or install salmo-snp and run
  `salmo-snp download`.
- The release is about 400 MB of Parquet tables. Python reads them with duckdb (`duckdb.sql("select ... from
  'public_af.parquet'")`) or pyarrow.

### Evaluation data

- **caQTL lead SNPs:** `molqtl.parquet` in the release, from nf-RASQUAL on the 12 BodyMap fish.
  - 1,057 caQTL leads (kinds 'ca') with eigenMT-adjusted p (BF) below 0.1, in brain, gonad, liver and muscle. There is
    no gill ATAC caQTL.
  - The `features` column gives the tissue, the peak and RASQUAL's pi; pi's allele direction is not confirmed.
  - The source is [datngu/nf-RASQUAL_paper](https://github.com/datngu/nf-RASQUAL_paper): Nguyen DT, Sandve SR, Lien S,
    Grønvold L. BMC Genomics 2025;26:1070.
  - Lead SNPs only, from 12 fish: low power and a winner's curse, so expect wide confidence intervals.
- **Genotypes of the 12 BodyMap fish**, for allelic imbalance:
  `https://salmobase.org/datafiles/datasets/nf-rasqual-data/12_samples_genotype_filtered_on_504.vcf.gz`.
  - They are imputed against the 504-fish panel; the DR2 INFO field gives imputation quality. The chromosomes are
    named ssa01 to ssa29, so rename them to 1 to 29.
  - Check how the VCF's sample names match J8 ... A22.
  - The ImmunoMap fish have no public genotypes. They could be called from their own reads later, as nf-RASQUAL did.
- **Known loci:** `catalog/known_loci.tsv` in the release (vgll3, six6 and others), as a sanity check, not a
  benchmark.
- **Baselines** to compare against:
  - salmo-snp's tiers and evidence: annotate the same variants with `snpscore annotate`;
  - the JASPAR motif rule (`motif.parquet`);
  - optionally DeepFARM's pretrained salmon DanQ model (github.com/datngu/DeepFARM), if it is on Ssal_v3.1.

## Plan

Work in steps. Report to G after steps 1, 4 and 6, and don't start the full run (step 5) before G has seen the pilot.

0. **Set up Orion.**
   - Find the GPU partition and its GPUs (`sinfo`, `scontrol show partition`) and the CUDA driver.
   - ChromBPNet pins TensorFlow 2.8, which needs CUDA 11.2 and cuDNN 8.1. Its README installs it with Python 3.8.
   - Use the Docker image `kundajelab/chrombpnet` through Apptainer or Singularity (with `--nv`), pinned to a digest.
     Or use a conda environment as the README says. Check that TensorFlow 2.8 runs on Orion's GPUs: very new GPUs
     may need a newer build.
   - Put large outputs on Orion's scratch or project storage, never in the git repository.
   - Never run heavy jobs on a login node: use SLURM (`sbatch`).
1. **Inventory.**
   - Find each condition's BAMs on Orion and check their reference (`@SQ` lines, chromosome names).
   - Collect QC per replicate: TSS enrichment and FRiP from nf-core's MultiQC.
   - Merge the chosen replicates per condition (`samtools merge`).
   - Write `samples.tsv`: condition, dataset, lab, BAMs used, reads and peaks. Report it to G.
2. **Inputs.**
   - Make the chromosome sizes file (1 to 29), the peaks (blacklist removed) and the background regions.
   - **Folds:** five folds of whole chromosomes (`chrombpnet prep splits`). Watch for Ss4R leakage: a test
     chromosome's homeologous arm may be in training. Use `synteny.parquet` to measure it: compare test metrics in
     LORe blocks, AORe blocks and non-duplicated sequence. If LORe test regions score clearly better, keep the
     homeologous partners of a fold's test chromosomes out of its training set.
3. **Bias models**, one per group (question 2 for G).
   - Use `chrombpnet bias pipeline` on background regions.
   - Check the QC report: the bias model should learn the Tn5 motif and no TF motifs. Look at `bw_shift_qc.png`: the
     pipeline assumes unshifted reads, which nf-core/atacseq 1.2.1 should give.
4. **Pilot.** Fold 0 for four conditions: Liver_Immature_Female, HeadKidney_invivo_pbs, Gill_Immature_Male and
   MidGastrulation.
   - Check the counts Pearson r and profile JSD on test peaks, and the motifs and footprints.
   - Score the caQTL leads and matched controls, and the allelic-imbalance sites of liver.
   - Measure training time and variant-scoring speed, and estimate the full run in GPU-hours.
   - Report to G before step 5.
5. **Full run.**
   - Train 27 conditions × 5 folds.
   - Score the variant set with variant-scorer for each fold (`variant_scoring.per_chrom.py`, `--no_hdf5`), then
     average over folds (`variant_summary_across_folds.py`).
   - Make every step resumable: one SLURM job per condition and fold, outputs kept when done.
6. **Benchmark** (see below) and **hand back to salmo-snp**.

## Evaluation

- **Model quality:** ChromBPNet's metrics on held-out chromosomes, per condition and fold: counts Pearson r and profile
  JSD in peaks, and the bias model's QC. Report them as a table.
- **caQTL enrichment:**
  - Compare the top 10% and top 1% of scores among caQTL leads with matched control SNPs. salmo-snp matches controls
    on distance to the nearest gene and on MAF bins (`snpscore benchmark`).
  - Use the model of the caQTL's own tissue, and also the largest score across conditions.
  - Compare with salmo-snp's current evidence over the same SNPs.
- **Allelic imbalance:** this is the strongest test, because it is within the same fish and the same assay, and has
  far more sites than the caQTLs.
  - At heterozygous sites of the BodyMap fish, count each allele's reads in each condition's ATAC BAMs.
  - Control for reference mapping bias, for example by remapping with WASP or by checking that both alleles map
    equally.
  - Test whether the sign of the predicted logFC agrees with the observed allelic ratio at significant sites, and how
    the two correlate.
  - Keep the test chromosomes held out: score with the fold whose test set holds the site.
- **Rules:** never tune on the caQTL or allelic-imbalance sets; they are tests. State every choice in the report.

## Significance: p-values against a shuffled null (G, 2026-11-29)

G asked for "some indication of the significance of the difference" in the SNP card's ChromBPNet predictions. On how
the field reports it, G then said: "write the brief, and make sure you do it correctly like was done in the paper".
The released models give each SNP its change (logFC), the rank of |logFC| among 100,000 random public SNPs and the
active-allele quantile, but no p-value. Their benchmark ran variant-scorer with `-n 0`, which makes no shuffled null:
its default is 10 shuffles a SNP.

**The method, as the paper and its code have it.** The paper is Marderstein, Kundu et al. 2025, "Mapping the regulatory
effects of common and rare non-coding variants across cellular and developmental contexts in the brain and heart"
(bioRxiv, doi:10.1101/2025.02.18.638922). It is the Kundaje lab's ChromBPNet variant study of 132 brain and heart
contexts. Its Methods section "Predicting variant effects using ChromBPNet models" says:
- the null is made of "empirical null distributions constructed by shuffling the 2114 bp sequence around each variant
  multiple times while preserving dinucleotide frequency";
- each shuffled sequence takes the variant's reference or alternate allele "at the center, resulting in a total of one
  million null variants" for each set of variants scored;
- "Each null variant was scored with the same procedure as the observed variants";
- the empirical P-value is "the proportion of null variants with an equally high or higher (more extreme) score", "for
  both the log2 fold change and JSD scores";
- the code is variant-scorer ("The code repository for scoring variants is at
  https://github.com/kundajelab/variant-scorer").

variant-scorer's commit 0e1e341 is the one the models' own benchmark used. In that commit (read 2026-11-29):
- **Drawing the null variants.** `create_shuffle_table` (src/utils/helpers.py) draws them from the run's own variant
  list. With `--total_shuf 1000000` it draws one million: without replacement when the list is longer than that, with
  replacement otherwise. Each null variant gets its own seed, a permutation of 0..n-1 made after
  `np.random.seed(--random_seed)` (default 1234).
- **Making each null variant.** `VariantGenerator(shuf=True)` (src/generators/variant_generator.py) takes the
  variant's 2,114-bp window from the genome. It shuffles the window with `deeplift.dinuc_shuffle`, using that seed, then
  puts the variant's own allele1 and allele2 at the centre (index 1,057). A null variant is thus the same substitution
  in a dinucleotide-shuffled copy of its own context.
- **Scoring.** Null variants are scored as the observed ones are: the same fold model, both strands averaged, and the
  same `--peaks` for the active-allele quantile.
- **P-values.** `get_pvals` (helpers.py), with N null scores:
  - right tail: p = (the number of null scores at least the variant's + 1) / (N + 1);
  - left tail: the same with at most;
  - both tails: twice the smaller of the two.

  `variant_scoring.per_chrom.py` writes right-tail p-values for the unsigned scores (`abs_logfc.pval`, `jsd.pval`,
  `abs_logfc_x_jsd.pval`, `active_allele_quantile.pval` and the other unsigned products). It writes two-tailed ones
  for the signed scores (`logfc.pval`, `logfc_x_jsd.pval` and the other signed products). With N = 1,000,000 the
  smallest p is about 1e-6.
- **Across folds.** `variant_summary_across_folds.py` averages each score over the five fold models
  (`<score>.mean`) and takes the geometric mean of their p-values (`<score>.mean.pval`). The Kundaje lab's own variant
  annotations carry these columns.
- **Reusing a null.** `--shuffled_scores` (`-sh`) gives a run a null that was already scored, so one null per fold
  model serves every set that fold scores.
- **The paper's cut-offs.** P < 0.01 for an effect in a context, P < 0.05 in some analyses, and P > 0.05 or 0.1 for no
  effect. Its analyses kept only variants in accessible chromatin. salmo-snp marks P < 0.01 (G, 2026-11-29; salmo-snp
  DECISIONS #81).

**What to make**, for each model released (brain, ovary, testis, liver, muscle and gill now, the ImmunoMap's three
head kidney models once their `scorer/` is published, and every later one the same way):
1. **One null per fold model, made by variant-scorer itself.** Use commit 0e1e341 and the fold's Keras
   `chrombpnet_nobias.h5`, as in the model card's command, but without `-n 0`:
   `variant_scoring.per_chrom.py -l <the benchmark's 100,000 random public SNPs> -sc chrombpnet -g <Ssal_v3.1
   chr1-chr29 FASTA> -s <chrom sizes> -m folds/fold_<k>/chrombpnet_nobias.h5 -p training_peaks.narrowPeak.gz -o
   <out>/fold_<k> --no_hdf5 --total_shuf 1000000 --random_seed 1234 --merge`.

   The 100,000 random public SNPs are the set behind `scorer/background.npz`. The run writes
   `fold_<k>.variant_scores.shuffled.tsv`, the null: 1,000,000 variants, about ten shuffles of each random SNP. It also
   writes the random SNPs' own scores with their p-values.

   Why the random SNPs: the paper drew its null from the sets it scored, which were genome-wide common and rare SNPs.
   The benchmark's random public SNPs are that kind of set. One null per fold then serves the score layers and the
   card's prediction of any SNP alike, so a p-value means the same everywhere.
2. **A pilot first.** Run one model, one fold, with `--total_shuf 10000`. Report the time to G, with the estimate for
   the whole run, before starting it. The whole run is 5 models × 5 folds × 1,000,000 null variants, each predicted 4
   times (both alleles on both strands).
3. **The score layers' p-values.** Score each layer's SNP set again with `-sh <out>/fold_<k>.variant_scores.shuffled.tsv`:
   the gill layer's 216,592 SNPs now, and liver's, brain's, ovary's and testis's when they are made. Score each SNP
   with all five folds and summarise them with `variant_summary_across_folds.py`: the layers use the mean of five
   (G, 2026-11-29; salmo-snp DECISIONS #82). Keep the held-out fold's scores too, for the benchmark.
4. **Publish the null** in each model's release folder on salmobase, as new files, with G's go-ahead. Nothing that is
   there changes; its SHA256SUMS gains the new files.
   - `scorer/null.npz`: each fold's sorted null scores as float32 arrays `fold_<k>_logfc`, `fold_<k>_abs_logfc` and
     `fold_<k>_jsd` (about 60 MB a model).
   - `scorer/background_mean.npz`: the 100,000 random public SNPs' mean-of-five `abs_logfc` and `jsd`, sorted, from
     step 1's runs summarised with `variant_summary_across_folds.py`. The mean of five then has percentiles, as the
     held-out scores have in `scorer/background.npz`.
   - `scorer/manifest.json` gains a `null` block (the file, its arrays, n (1,000,000), the base set, `total_shuf`,
     `random_seed`, variant-scorer's commit, and the p-value rule: `get_pvals` with the tails above) and a
     `background_mean` block.
   - `scorer/chrombpnet_predict.py` computes `logfc_pval`, `abs_logfc_pval` and `jsd_pval` from the null by the same
     rule: per fold, and as their geometric mean with `--folds all`.
   - `--self-test` checks those p-values against variant-scorer's `.pval` columns for the release's test variants.
     `scorer/test_variants.tsv` gains them, from a variant-scorer run with `-sh`.
5. **A report for G's cut-off.** Give the share with P < 0.01 and with P < 0.05, for the 100,000 random public SNPs
   and for each layer's SNPs, both by the held-out fold and by the mean of five. Show the null's |logFC| and JSD
   quantiles beside the random SNPs'.

**Hand back:**
- the files above;
- the variant-scorer commands with their SLURM job IDs;
- the pilot's timing;
- the table of step 5;
- each score file from the mean of five folds (#82): `score` = `abs_logfc.mean`, `effect` = `logfc.mean`,
  `percentile` = the rank of `abs_logfc.mean` in `background_mean.npz`, and two more columns:
  - `pvalue`: the empirical p-value of `score` (`abs_logfc.mean.pval`, the geometric mean of the folds'
    `abs_logfc.pval`);
  - `jsd_pvalue`: the same for the JSD (`jsd.mean.pval`).

salmo-snp reads these two columns once it supports them, in its next pull request; until then they are kept.

**What salmo-snp then does** (the cloud chat's work, by pull request):
- the card's predictions run all five folds of each model and show their mean, as variant-scorer's summary does
  (#82), and each model's p-value: the geometric mean of the five folds' p-values (`lib/predict.py` reads
  `scorer/null.npz`), with P < 0.01 marked (#81);
- the score layers carry `pvalue`, and the Table, the card and the Locus browser show it.

The request, as text for that chat:

```
Add empirical p-values to the ChromBPNet variant scores, made exactly as Marderstein, Kundu et al. 2025 made them with
variant-scorer (salmo-snp docs/CHROMBPNET.md, "Significance: p-values against a shuffled null").
1. Per model (gill, liver, brain, ovary, testis) and fold (0-4): variant-scorer commit 0e1e341, variant_scoring.per_chrom.py
   on the benchmark's 100,000 random public SNPs, with the fold's chrombpnet_nobias.h5, training_peaks.narrowPeak.gz as
   --peaks, and --no_hdf5 --total_shuf 1000000 --random_seed 1234 --merge (not -n 0). Keep
   fold_<k>.variant_scores.shuffled.tsv: the fold's null of 1,000,000 dinucleotide-shuffled variants.
   Pilot first: one model, one fold, --total_shuf 10000. Report the time and the full estimate to G before the full run.
2. Score the gill layer's 216,592 SNPs again with -sh <that fold's shuffled table>, by all five folds, summarised with
   variant_summary_across_folds.py (mean scores, geometric-mean p-values): salmo-snp uses the mean of five. Keep the
   held-out fold's scores for the benchmark.
3. With G's go-ahead, publish in each model's release folder, as new files:
   - scorer/null.npz: per fold, the sorted float32 arrays logfc, abs_logfc and jsd;
   - scorer/background_mean.npz: the random public SNPs' mean-of-five abs_logfc and jsd, sorted, for percentiles;
   - a null block in scorer/manifest.json;
   - chrombpnet_predict.py computing the same p-values: get_pvals, (number at least as extreme + 1) / (N + 1); the
     right tail for abs_logfc and jsd, both tails for logfc;
   - test_variants.tsv with variant-scorer's .pval columns, for --self-test.
4. Hand back:
   - the commands and SLURM job IDs;
   - the share of the random public SNPs and of the gill layer's SNPs with P < 0.01 and with P < 0.05;
   - the gill score file from the mean of five: score abs_logfc.mean, effect logfc.mean, percentile (its rank in
     background_mean.npz), pvalue (abs_logfc.mean.pval) and jsd_pvalue (jsd.mean.pval).
```

## What to hand back to salmo-snp

1. **Score files** in salmo-snp's format (its `snpdata/README.md`, "A per-variant score"):
   - a tab-separated file, gzipped, with the header `chrom pos ref alt score`;
   - pos is 1-based, Ssal_v3.1, chromosomes "1" to "29", one row per variant;
   - alleles exactly as in `public_af.parquet`;
   - a bigger score means a stronger predicted effect, because salmo-snp ranks scores into percentiles. Use |logFC|,
     or the integrative score (`abs_logfc_x_jsd_x_active_allele_quantile`) if the benchmark favours it;
   - variants that weren't scored are left out;
   - since 2026-11-25 two more columns are read when the header names them: `effect`, the signed log2 fold change
     (alt over ref), which the portal draws as a tick up in red or down in blue and as an arrow in the Table, and
     `percentile`, the scorer's rank of |logFC| among its 100,000 random public SNPs, which then replaces the rank
     salmo-snp would compute within the file. The first such file is the gill model's: the request, with the SNP
     set and the address, is in salmo-snp's docs/ORION.md ("The next build", What it needs first).
   - since 2026-11-29, `pvalue` and `jsd_pvalue`: the empirical p-values of |logFC| and of the JSD against a shuffled
     null, from the same scoring as `score` ("Significance: p-values against a shuffled null", above). salmo-snp reads
     them once it supports them.
2. **A layers.yaml entry** for each file, written for G to add:
   ```yaml
     - name: chrombpnet
       type: point
       format: variant_scores
       file: chrombpnet_scores.tsv.gz
       label: ChromBPNet
       description: predicted effect of the alt allele on ATAC accessibility, largest |logFC| over the 27 AQUA-FAANG conditions (mean of 5 folds); scored set = ...
       citation: ...
       licence: ...
   ```
   ROADMAP I15 also names `model`, `version` and `scored_set`; put them in the description if the build doesn't
   read them yet.
3. **The full per-condition table** (Parquet: chrom, pos, ref, alt, and per condition logfc, jsd and active-allele
   quantile), for G to choose further layers from.
4. **A method note:**
   - software and versions, image digest, peaks, folds, bias models, QC table, benchmark results, the scored set,
     and known caveats (gill quality, LORe mappability, 12-fish caQTLs);
   - citations: ChromBPNet (Pampari A, et al., bioRxiv 2024, doi:10.1101/2024.12.25.630221; check whether it is
     published by now), variant-scorer (github.com/kundajelab/variant-scorer), AQUA-FAANG (above) and nf-RASQUAL
     (above).
5. **Where the files go:** G puts them where salmo-snp's `snpdata build` reads raw data, and they go into the next
   salmo-snp release. In salmo-snp, scores are shown and never counted until G sets a weight (`weights.yaml`
   `variant_scores: {}`, DECISIONS #33).

## Rules for this repository

- **Never commit data:** no BAMs, FASTQs, genotypes, model weights or score tables. Commit code, configuration,
  `samples.tsv` and small reports (QC tables, plots). Add `.gitignore` entries for the work folders on the first day.
- **No breeder data,** not even for testing.
- **Keep it small:**
  - plain bash and `sbatch` scripts, one per step, driven by `samples.tsv` and one `config.yaml`;
  - add a workflow manager only if G agrees;
  - log each SLURM job's ID and outcome in the step's report.
- **Pin versions:** the ChromBPNet image digest or package version, variant-scorer's commit, and the genome file's
  checksum.
- **Record decisions:** put each of G's answers under Decided in this file, with the date.

## Links

- ChromBPNet: [repository](https://github.com/kundajelab/chrombpnet) (MIT),
  [wiki](https://github.com/kundajelab/chrombpnet/wiki) (preprocessing, training, output format, FAQ),
  [preprint](https://www.biorxiv.org/content/10.1101/2024.12.25.630221v1)
- variant-scorer: [repository](https://github.com/kundajelab/variant-scorer) (MIT); commit 0e1e341 made the models'
  benchmark and makes the shuffled null
- Marderstein, Kundu et al. 2025, the shuffled null's method:
  [preprint](https://www.biorxiv.org/content/10.1101/2025.02.18.638922v1.full)
- AQUA-FAANG on salmobase: [README](https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html) and the
  [nf-core results](https://salmobase.org/datafiles/datasets/Aqua-Faang/nfcore/)
- DeepFARM: [preprint](https://www.biorxiv.org/content/10.1101/2025.02.21.639224) (a possible baseline)
- salmo-snp: `snpdata/README.md` ("Release format", "A per-variant score"), `docs/ROADMAP.md` (I15, I16) and
  `docs/DECISIONS.md` (#33)
