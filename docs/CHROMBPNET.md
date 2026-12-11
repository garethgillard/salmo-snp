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
   (salmo-snp DECISIONS #33). Since 2026-12-08 they count: 1 point when any of the 14 models' mean of five reaches
   |log2 FC| 0.5, once (G, after the test among SNPs inside peaks, salmo-snp SCORING.md section 6; DECISIONS #53).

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

- Since 2026-12-01 the set is every public SNP of the current release (salmo-snp's 504-fish panel and the Synchrosmolt
  parents, 9,287,918 SNPs, on salmobase): "Every model in the portal, and precomputed effects for every public SNP",
  below. What follows was the set at the start.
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

## Every model in the portal, and precomputed effects for every public SNP (G, 2026-12-01)

G, 2026-12-01: "we have the full data from all conditions trained with chrombpnet, we also have all of the testing
done to get the p-values. Can you make sure this is setup with the next pull to the site. Next I need to get
chrombpnet to run testing for all known snps, so that we have precomputed results for this. I don't know how long this
will take, but we should have an estimate and ideally less than a week from now ... set up and estimate the time
first, and to have the full dataset on hand to work with. These precomputed values we can then draw upon to make the
result faster when looking up snp effects, and have these as viewable tracks already."

**Where things stand** (read on salmobase and in this repository's reports, 2026-12-01 14:00 UTC):

| Models | On salmobase | `scorer/` (the card's Predict button) | Shuffled null (p-values) |
|---|---|---|---|
| Brain, Ovary, Testis, Liver, Gill | yes | yes | made on Orion (step 11), not published yet ("Not yet", G, 30 November; being uploaded, G, 1 December) |
| Muscle | yes | yes | not made |
| HeadKidney_invivo_pbs, _polyIC, _vibrio | yes | none (their cards: "this release has no scorer") | not made |
| LateBlastulation, MidGastrulation, EarlySomitogenesis, MidSomitogenesis, LateSomitogenesis | yes | none | not made |

salmo-snp lists all 14 models (`snpportal/snpportal/lib/models.yaml`): a model without `scorer/` shows 'not published
yet' on the card and runs as soon as its files are published, with no new salmo-snp version. An install that fetched a
model's files before checks the model's `SHA256SUMS` once a day and fetches again what changed, so a new
`scorer/manifest.json` with its `null` block brings the p-values to the NREC demo and to local installs within a day;
salmobase's own portal reads the published files in place.

### Part 1: every model on the card, with p-values (for the next deploy)

1. **Publish the five nulls** (Brain, Ovary, Testis, Liver, Gill: `scorer/null.npz`, the `null` block of
   `scorer/manifest.json`, `test_variants.tsv` with the p-values, `chrombpnet_predict.py` 1.1.0), as G says.
2. **`scorer/background_mean.npz`** for each model with a null: the 100,000 random public SNPs' mean-of-five
   `abs_logfc` and `jsd` (from the null runs' `all.mean.variant_scores.tsv`), sorted float32, and a `background_mean`
   block in the manifest. The card then ranks the mean of five among the mean of five (now it gives the held-out
   fold's rank).
3. **`scorer/` for the eight models without one** (the three head kidney models, the five DevMap stages), as the
   BodyMap models' were made (step 7: ONNX folds, `background.npz`, `peak_counts.npz`, `test_variants.tsv`,
   `--self-test` with both backends).
4. **Nulls for the nine models without one** (Muscle, the three head kidney models, the five DevMap stages), with the
   same command as the five (`scripts/11_null_array.sbatch`): 45 fold runs at about 5.4 GPU-hours each, about 243
   GPU-hours. Each run also scores the 100,000 random SNPs, which `background.npz` (item 3) and
   `background_mean.npz` (item 2) need.

### Part 2: precomputed effects for every public SNP

**The SNPs.** Every single-base public SNP of salmo-snp's current release `atlantic_salmon-Ssal_v3.1-2026-11-26`
(https://salmobase.org/datafiles/datasets/salmo-snp/releases/atlantic_salmon-Ssal_v3.1-2026-11-26/): the 504-fish panel
(`public_af.parquet`, 7,572,540 SNPs) and the Synchrosmolt parents (`synchrosmolt_af.parquet`, 3,993,949), 9,287,918
SNPs together, one row each for (chrom, `end` as the 1-based position, ref, alt), the alleles exactly as there. Add
the known-locus SNPs of `catalog/known_loci.tsv` (rows with ref and alt) that are not among them. Counted in this
session against the 14 models' `training_peaks.narrowPeak.gz` (MACS2 intervals):

| SNPs | Count | Share |
|---|---|---|
| In a training peak of at least one model | 1,581,498 | 17.0% |
| Within 500 bp of one | 4,276,965 | 46.0% |
| Within 1 kb of one | 5,749,537 | 61.9% |
| All | 9,287,918 | 100% |

In each model's own peaks: Brain 416,478; Ovary 529,648; Testis 365,931; Liver 441,906; Muscle 824,271; Gill 216,592;
head kidney PBS 199,596, poly I:C 198,002, Vibrio 191,490; LateBlastulation 180,001; MidGastrulation 218,294;
EarlySomitogenesis 190,452; MidSomitogenesis 201,617; LateSomitogenesis 194,325 (4,368,603 SNP-model pairs).

**The cost** at step 4's measured speed (13.7 ms a SNP for one fold model on one RTX 8000, variant-scorer, both
strands; the GPU is the limit), before the peak predictions (0.3-0.8 h a fold model, reused where kept):

| Set | 14 models x 5 folds (#82) | Days on 6 GPUs | Held-out fold only | Days on 6 GPUs |
|---|---|---|---|---|
| All 9,287,918 | 2,474 GPU-h | 17.2 | 495 GPU-h | 3.4 |
| Within 500 bp of a peak (4,276,965) | 1,139 GPU-h | 7.9 | 228 GPU-h | 1.6 |
| In a peak of any model (1,581,498) | 421 GPU-h | 2.9 | 84 GPU-h | 0.6 |
| Each model on its own peaks (4,368,603 pairs) | 83 GPU-h | 0.6 | 17 GPU-h | 0.1 |

With part 1's nulls (about 243 GPU-hours), every SNP with every fold model is about 2,700 GPU-hours, nearly three
weeks on six GPUs: more than G's week. Claude's plan, for G to confirm once the estimate is measured:
- **Stage 1, within the week:** part 1, then every SNP in a peak of any model (1,581,498) with all 14 models and all
  five folds, the mean of five with geometric-mean p-values (#82): about 243 + 421 = 664 GPU-hours, about 4.6 days on
  six GPUs if the GPUs stay ours. These are the SNPs where the models' predictions mean the most (the paper's
  analyses kept only variants in accessible chromatin), and every one has all 14 models, so the portal's rows are
  complete. If GPUs are short, each model on its own peaks first (83 GPU-hours) is a useful first delivery.
- **Stage 2, after, as G decides:** the other 7.7M SNPs, in order of distance to a peak. All five folds take about
  2,050 GPU-hours, two weeks on six GPUs; the held-out fold alone about 410 (2.9 days), but then those rows would not
  be the mean of five that #82 asks for. Half precision might be 2-3 times faster (step 4), but variant-scorer does not
  offer it, so it needs a test of agreement with FP32 and G's OK first.
- Scoring need not wait for a model's null: variant-scorer's per-fold scores can be given their p-values afterwards by
  the same `get_pvals` rule against the fold's null, as was replayed exactly on 30 November.

**First, before any long run:**
1. Set up the SNP list (above) and the work folders; run a pilot of one model, one fold, about 100,000 SNPs on the GPU
   type you will use, and time it.
2. Report to G: the measured rate, the GPUs you can have now, the estimate for each stage above (and for anything
   faster you find), and what you recommend. Start the long runs on G's go-ahead.
3. Keep a progress line per job, as for the nulls, so the end can be predicted.

**What to hand back, per model** (names as salmo-snp's `models.yaml`: `chrombpnet_brain`, `chrombpnet_ovary`,
`chrombpnet_testis`, `chrombpnet_liver`, `chrombpnet_muscle`, `chrombpnet_gill`, `chrombpnet_head_kidney_pbs`,
`chrombpnet_head_kidney_polyic`, `chrombpnet_head_kidney_vibrio`, `chrombpnet_late_blastulation`,
`chrombpnet_mid_gastrulation`, `chrombpnet_early_somitogenesis`, `chrombpnet_mid_somitogenesis`,
`chrombpnet_late_somitogenesis`):
- `scores/chrombpnet_<key>.tsv.gz`, salmo-snp's score file (the next section), from the mean of five: `score` =
  `abs_logfc.mean`, `effect` = `logfc.mean`, `percentile` = its rank in `background_mean.npz`, `pvalue` =
  `abs_logfc.mean.pval` (the geometric mean of the folds'), `jsd_pvalue` = `jsd.mean.pval`; one row per scored SNP,
  in genome order. salmo-snp reads all five columns (since 2026-12-01).
- `scores/chrombpnet_<key>.parquet`, the full dataset to work with: per SNP each fold's logFC, |logFC|, JSD,
  active-allele quantile and p-values, the mean of five, and the held-out fold's scores (float32). salmo-snp can then
  draw the card's five fold dots without running the model.
- Both in the model's folder on salmobase, as new files (its `SHA256SUMS` gains them), as G says. The gill folder's
  `scores/chrombpnet_gill.tsv.gz` stays as published until salmo-snp's next build takes the new one.
- A summary: rows per model, GPU-hours, SLURM job IDs, the shares with P < 0.01 and P < 0.05 (in peaks and all), and a
  check of 200 random rows against the scorer's `--folds all` (the card's way of computing).
- A `layers.yaml` entry per model for G (salmo-snp's biology file), as under "What to hand back" below.

**Handed back (2026-12-07):** every model's `scores/` on salmobase, with READMEs: 1,581,477 SNPs (the release's
1,581,500 in a peak of any model, less 23 within 948 bp of the start of chromosomes 2, 6 and 15), the same SNPs in the
same order in all 14 files; checked by the cloud chat (sha256, order, every SNP in the release). In salmo-snp they are
one layer, `chrombpnet` (G, 2026-12-07; DECISIONS #83-#86), not 14.

**What salmo-snp then does** (the cloud chat, by pull request): each file becomes a score layer of the next data
release (built on Orion; G adds the layers). The Table's ChromBPNet column, the SNP card and the Locus browser's
'Predicted allele effects' rows (a track per model) then show the precomputed effects at once; the card's Predict
button runs the models only for a SNP outside the precomputed set, and for the profiles. A layer of the 1.58M SNPs is
about 57 MB in a release (the gill layer is 4.7 MB for 216,586 SNPs, plus the p-values), 0.8 GB for the 14 models;
all 9.3M SNPs would be about 4.7 GB, so what a downloaded release holds is G's choice when stage 2 comes.

The request, as text for that chat (G, 2026-12-01: "The models will come to salmobase in time. Don't wait for them.
Get ready for the prompt to run the predictions on public snp dataset"):

```
Precompute ChromBPNet effects for every public SNP, for salmo-snp. Its docs/CHROMBPNET.md, section "Every model in
the portal, and precomputed effects for every public SNP" (github.com/garethgillard/salmo-snp, main), has the
details and the numbers; publishing to salmobase goes on as G says and nothing here waits for it.

The SNPs: every single-base SNP of salmo-snp release atlantic_salmon-Ssal_v3.1-2026-11-26 on salmobase
(datafiles/datasets/salmo-snp/releases/<release>/public_af.parquet and synchrosmolt_af.parquet: 9,287,918 distinct
chrom, end (the 1-based position), ref, alt; the alleles exactly as there), plus the SNP rows of its
catalog/known_loci.tsv that are not among them. 1,581,498 of them lie in a training peak of at least one model.

The models: all 14 (Brain, Ovary, Testis, Liver, Muscle, Gill; HeadKidney_invivo_pbs, _polyIC, _vibrio;
LateBlastulation, MidGastrulation, EarlySomitogenesis, MidSomitogenesis, LateSomitogenesis), all five folds each,
scored as the nulls were (variant-scorer 0e1e341, both strands), then the mean of five with geometric-mean p-values
against each fold's shuffled null (variant_summary_across_folds.py; salmo-snp DECISIONS #81, #82). The nine models
without a null yet (Muscle, the head kidney three, the DevMap five) get theirs as step 11 made the others (about 243
GPU-hours); scoring need not wait for a null, as p-values can be added afterwards by the same get_pvals rule.

First: make the SNP list and the work folders, time a pilot (one model, one fold, about 100,000 SNPs) on the GPUs you
can have, and report the estimate to G before any long run. At step 4's 13.7 ms a SNP per fold model on an RTX 8000:
the in-peak SNPs with 14 models x 5 folds are about 421 GPU-hours (2.9 days on six GPUs); all 9.29M about 2,474 (17
days). Proposed, for G to choose: stage 1, within the week, the missing nulls and the in-peak SNPs (about 664
GPU-hours, 4.6 days on six GPUs; each model on its own peaks, 83 GPU-hours, if GPUs are short); stage 2, the other
7.7M SNPs, nearest the peaks first, as G decides.

Hand back, per model (named as salmo-snp's models.yaml: chrombpnet_brain ... chrombpnet_late_somitogenesis):
- scores/chrombpnet_<key>.tsv.gz: chrom pos ref alt score effect percentile pvalue jsd_pvalue, from the mean of five
  (score abs_logfc.mean, effect logfc.mean, percentile its rank among the 100,000 random public SNPs' mean of five,
  pvalue abs_logfc.mean.pval, jsd_pvalue jsd.mean.pval), one row per scored SNP, in genome order;
- scores/chrombpnet_<key>.parquet: the full dataset, every fold's logFC, |logFC|, JSD, active-allele quantile and
  p-values, the mean of five and the held-out fold's (float32);
- both into the model's salmobase folder when G says (new files, its SHA256SUMS updated);
- a summary: SNPs scored, GPU-hours, SLURM job IDs, and the shares with P < 0.01 and P < 0.05 per model.
Alongside, when convenient: scorer/ for the eight models without one (as step 7) and scorer/background_mean.npz for
every model, so that the portal's card can run all 14 and rank the mean of five.
```

## The models on fSalSal1 (planned, G 2026-12-10)

This is not asked yet. G sends it when the plan is agreed (salmo-snp's docs/FSALSAL1.md, DECISIONS #87-#93).

salmo-snp's next big update moves Atlantic salmon to the fSalSal1 assembly (NCBI GCF_965601325.2), with every layer
made there (G: "a version with all data realigned and analysis to fSalSal1 ... So we just need the other layers,
like chrombpnet"). AQUA-FAANG re-analysed its data on fSalSal1 in November 2026: salmobase
`datasets/Aqua-Faang/alt_genomes/fSalSal1/`, whose README says how. For this repository, that means the 14 models
again, as v2:

1. **The inputs on fSalSal1.**
   - The ATAC read alignments. The re-analysis published no BAMs, so use the ones it made on Orion if they are kept,
     or run nf-core atacseq 2.1.2 again from its samplesheets (`nfcore/AtlanticSalmon/<map>/ATAC/.../samplesheet.csv`).
   - The merged-replicate MACS2 peaks: `results/bwa/merged_replicate/macs2/narrow_peak/`.
   - The blacklist: `blacklist/AtlanticSalmon_blacklist.bed`, 5,237 regions and 520 Mb, more than on Ssal_v3.1.
   - The genome with chromosomes 1-29 that salmo-snp's release uses. The chat on Orion publishes it under salmobase
     `genomes/AtlanticSalmon/fSalSal1/`.
2. **The 14 models x 5 folds.** Use the same chromosome folds as v1 (the chromosome numbers are the same), the same
   settings, and v1's checks. Report the training time per model early: the update waits on this more than on
   anything else.
3. **The nulls, then the scores.** Make the nulls as in "Significance" above. Then score the public SNPs inside a
   training peak of any model, as in Part 2 of "Every model in the portal". The scoring waits for salmo-snp's public
   sites on fSalSal1 (DECISIONS #87: called again or converted), so train and make the nulls first.
4. **Publishing.** Put the models in `chrombpnet/AtlanticSalmon/v2/<Model>/`, laid out as v1, with the scorer files
   for the card's Predict button. v1 stays for the Ssal_v3.1 releases.
5. **A check to report.** Compare the effects of the same SNPs, model by model: v1 on Ssal_v3.1 against v2 on
   fSalSal1, for the SNPs that convert between the two. They should agree closely where the sequence around the SNP
   is the same.

## What to hand back to salmo-snp

1. **Score files** in salmo-snp's format (its `snpdata/README.md`, "A per-variant score"):
   - a tab-separated file, gzipped, with the header `chrom pos ref alt score`;
   - pos is 1-based, Ssal_v3.1, chromosomes "1" to "29", one row per variant;
   - alleles exactly as in `public_af.parquet`;
   - a bigger score means a stronger predicted effect, because salmo-snp ranks scores into percentiles. Use |logFC|,
     or the integrative score (`abs_logfc_x_jsd_x_active_allele_quantile`) if the benchmark favours it;
   - variants that weren't scored are left out;
   - since 2026-11-25 two more columns are read when the header names them: `effect`, the signed log2 fold change
     (alt over ref), which the portal draws as a dot up in red or down in blue and as an arrow in the Table, and
     `percentile`, the scorer's rank of |logFC| among its 100,000 random public SNPs, which then replaces the rank
     salmo-snp would compute within the file. The first such file is the gill model's: the request, with the SNP
     set and the address, is in salmo-snp's docs/ORION.md ("The next build", What it needs first).
   - since 2026-11-29, `pvalue` and `jsd_pvalue`: the empirical p-values of |logFC| and of the JSD against a shuffled
     null, from the same scoring as `score` ("Significance: p-values against a shuffled null", above). salmo-snp reads
     both since 2026-12-01 and shows the first beside the effect (the Table, the card).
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
5. **Base contributions:** each model's `tracks/<name>.contrib_counts.bw` in its release folder on salmobase (the
   DeepSHAP contributions of the counts head, per base, in the 2,114 bp around each training-peak summit). The portal
   reads them where they are, as the Locus browser's Base contributions group (G, 2026-12-11; salmo-snp's
   `snpportal/lib/models.yaml` names each file): keep that name and place, and the files' zoom levels (16 bp and
   coarser), which wide views read. A new file in place of an old one needs no new salmo-snp version.
6. **Where the files go:** G puts them where salmo-snp's `snpdata build` reads raw data, and they go into the next
   salmo-snp release. In salmo-snp, scores are shown and counted only as G sets in `weights.yaml` (DECISIONS #33):
   since 2026-12-08 the 14 models count 1 point when any model's mean of five reaches |log2 FC| 0.5, once
   (`variant_scores: {chrombpnet: {min_score: 0.5}}`, #53). So a change to the scores (a new scoring of the same
   SNPs, more SNPs scored) changes tiers: say so in the hand-back, and salmo-snp rebuilds its pools.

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
