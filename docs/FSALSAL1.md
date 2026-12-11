# Atlantic salmon on fSalSal1: plan of the update (2026-12-10)

Held for the next big release (G, 2026-12-11: "We'll hold on the new genome version for the next big release"):
0.2.0 stays on Ssal_v3.1, and nothing here starts before G says so.

G asked how far salmo-snp is from offering fSalSal1 as an assembly to score SNPs against. Two answers were possible:
converting fSalSal1 positions to a Ssal_v3.1 release (the code is merged; only the alignment is missing), or a release
built on fSalSal1. G (2026-12-10): "The only update worth doing would be to have a version with all data realigned
and analysis to fSalSal1. Aqua-faang data is already available for V4 genome on salmobase. So we just need the other
layers, like chrombpnet. I think this should be one big update though."

So this is ROADMAP I20, delivered as one update. A salmo-snp version gets a salmon release built on fSalSal1, with
every layer made on that assembly. The release, the retrained ChromBPNet models, the code and the docs arrive
together. Rainbow trout is not affected. This file is the plan: what exists on fSalSal1 now (checked 2026-12-10),
what each layer needs, who does it, the order of work and G's questions (DECISIONS #87-#93). Nothing here is built
yet.

## The assembly

- **fSalSal1** (EBP-Nor, submitted by ELIXIR Norway, 2025). GenBank GCA_965601325.1. NCBI's newest RefSeq version is
  GCF_965601325.2, whose annotation RS_2026_09 is from September 2026.
  - Both versions have the same chromosome sequences: OZ271732.1-OZ271760.1 are NC_138291.1-NC_138319.1, with the
    same lengths. GCF_965601325.1's report listed them apart; .2 pairs them as identical.
  - AQUA-FAANG used GCF_965601325.2 with its RefSeq annotation.
- **Chromosome names:** AQUA-FAANG names the chromosomes 1-29 and MT, as Ensembl does, and keeps the unplaced
  scaffolds' NW_ names. Its `fSalSal1_chromosome_alias.tsv` maps them to the RefSeq, GenBank and ssaNN names.
  salmo-snp keeps 1-29, so users see the same chromosome names; the positions change.
- **What has no fSalSal1 version** (checked 2026-12-10):
  - Ensembl: release 116 and its rapid release, which has four other salmon assemblies. So there are no Ensembl
    genes, regulatory build, Compara GERP or BioMart orthologues.
  - EVA's rs IDs: release 10 has only Ssal_v3.1 and ICSASG_v2.
  - salmobase's own gene, orthologue and synteny tables (`TSV/`).
  - The ChromBPNet models (`chrombpnet/AtlanticSalmon/v1` is Ssal_v3.1).
  - A genome folder under `genomes/AtlanticSalmon/`.

## What AQUA-FAANG has on fSalSal1

salmobase `datasets/Aqua-Faang/alt_genomes/fSalSal1/` holds the November 2026 re-analysis of the DevMap, BodyMap and
ImmunoMap. Its README checks each step against the Ssal_v3.1 results.

- **Unified robust ATAC peaks v1:** 329,746 peaks (Ssal_v3.1 v3 has 328,894). They cover the same 27 conditions and
  carry the chromatin-state labels.
  - Gill and the ImmunoMap use models retrained on fSalSal1. The gill labels therefore differ from Ssal_v3.1: more
    Active TSS, a Flanking upstream state and no Unknown 2.
  - Every label in the file is one the Ssal_v3.1 release has, so weights.yaml's state lists need no change. This
    was checked over all 329,746 rows.
- **Chromatin states** for each condition (`.bed`, `.bb`).
- **Blacklist:** 5,237 regions, 520 Mb. fSalSal1 assembles more repeat sequence than Ssal_v3.1.
- **nf-core results** (atacseq 2.1.2, chipseq 2.1.0, rnaseq 3.28.0), published without BAM files.
  - The merged-replicate MACS2 peaks for the summits are under `results/bwa/merged_replicate/macs2/narrow_peak/`.
    The Ssal_v3.1 release reads them under `mergedReplicate/macs/narrowPeak/`.
  - The bigWigs are in the trackhubs.
  - RSEM gene results cover seven tissues (brain, distal intestine, gill, gonad, head kidney, liver, muscle) on
    RefSeq genes.
- **Trackhubs** for BodyMap, DevMap and ImmunoMap, genome `fSalSal1`. They have no BAM tracks.
- **Not included:** assay counts and CPM, and TFBS. salmo-snp uses neither; it scans JASPAR itself.

## Layer by layer

Rows in the order of snpdata/layers.yaml. "Ready" means the fSalSal1 data exists and only the registry and code are
needed.

| Layer | Now (Ssal_v3.1) | On fSalSal1 | Who |
|---|---|---|---|
| genome | Ensembl 116 soft-masked FASTA (salmobase copy) | NCBI GCF_965601325.2, chromosomes renamed 1-29 by the alias table, bgzipped and indexed, published under `genomes/AtlanticSalmon/fSalSal1/`. NCBI's lower case is WindowMasker's, not Ensembl's RepeatMasker masking. The assay check reads repeats from the soft-masking, so the plan is to mask with RepeatMasker and salmobase's salmon library (`datasets/Salmon_repeats`, `ssal_repeats_5.2.fa`) | Orion |
| aliases | salmobase `alias_filtered.txt` | AQUA-FAANG's `fSalSal1_chromosome_alias.tsv` | code |
| chromatin | unified peaks v5, 27 conditions | unified peaks v1, 27 conditions | ready |
| summit | nf-core merged-replicate peaks | the same, at nf-core 2.1.2's paths | ready |
| region, gene, transcripts | Ensembl 116 | NCBI RefSeq RS_2026_09 as the only gene set (#91) | code |
| transcripts_ncbi | NCBI on Ssal_v3.1 | becomes the gene set above | code |
| regbuild | Ensembl regulatory build | none (#90) | G |
| gerp | Ensembl Compara, 65 fish | none (#89) | G |
| pike, cne | AQUA-FAANG salmon-trout-pike alignment on Ssal_v3.1 | none (#89) | G |
| blacklist | AQUA-FAANG | AQUA-FAANG fSalSal1 | ready |
| lore | AQUA-FAANG table | none (#92) | G |
| gene_ortholog | Ensembl BioMart (human, zebrafish) | NCBI's gene_orthologs (#91) | code |
| ss4r | AQUA-FAANG salmon-trout quartets, Ensembl 106 genes | none on RefSeq genes (#91) | G |
| public_af, flank_variants | the 504-fish panel (7,572,808 SNPs) | re-called or converted (#87) | G |
| synchrosmolt_af | 112 parents, whole genome (on Orion) | re-called or converted (#87) | G |
| motif | JASPAR 2024 scan of the public sites | scanned again once the public sites exist | build |
| chrombpnet | 14 models (salmo-chrombpnet v1) | retrained and rescored on fSalSal1 | ChromBPNet chat |
| molqtl | nf-RASQUAL lead SNPs | rerun or converted (#88) | G |
| cm | Brekke 2023 linkage map | converted (#92) | code |
| expression | nf-RASQUAL RNA counts, 4 tissues, Ensembl genes | AQUA-FAANG's fSalSal1 RNA-seq, 7 tissues, RefSeq genes (#91) | ready |
| bgee | Bgee 16, Ensembl genes, never shown | dropped (#91) | |
| rsid | EVA release 9 | EVA's Ssal_v3.1 placements, converted with an allele check (#92) | code |
| liftover | from ICSASG_v2 (EVA blocks) | from Ssal_v3.1 (the alignment) and from ICSASG_v2 (#93) | code, Orion |
| flank_keys | from the public sites | from the new public sites | build |
| synteny | salmobase 2021-11 | converted (#92) | code |
| catalog | 40 SNP and 6 SV rows | converted with an allele check, then vetted by G (#92) | code, G |
| demo, demo_svs | 50,000 sites of the 12-fish VCF, synthetic files | from the new panel; synthetic files made again | build |
| tracks (browser) | AQUA-FAANG trackhubs on Ssal_v3.1 | AQUA-FAANG's fSalSal1 trackhubs (`snpdata tracks`) | code |
| models.yaml (Predict) | the v1 models | the retrained models | ChromBPNet chat, code |

One alignment of the two assemblies serves every conversion: `prep/align_assemblies.py`. It is about 5 hours on 4
cores, faster on Orion. Users' lists on Ssal_v3.1 need it too. It was made for the other direction (fSalSal1
positions into a Ssal_v3.1 release), and the PAF serves both. On chromosome 25, 94.5% of the public sites converted.

## Who does what

- **The chat on Orion** (docs/ORION.md):
  - the genome: rename, mask and publish it;
  - the alignment of the two assemblies;
  - the panels if they are re-called (#87), and nf-RASQUAL if it is rerun (#88);
  - test builds (not published), then the release build, its checks and publishing;
  - trout's pool made again for the new salmo-snp version.
- **The ChromBPNet chat** (docs/CHROMBPNET.md, "The models on fSalSal1"):
  - the ATAC alignments on fSalSal1: the re-analysis published no BAMs, so use those it made where it ran, or run
    nf-core atacseq again with its samplesheets;
  - the 14 models x 5 folds, trained with the same chromosome folds;
  - the nulls, then the scores of the public SNPs in peaks once the public sites on fSalSal1 exist;
  - the scorer files for the card's Predict button.
- **This chat**, by pull request:
  - a layer registry for fSalSal1 beside layers.yaml while it is built; it becomes layers.yaml at the update, and the
    Ssal_v3.1 one stays in the tags of earlier versions;
  - snpdata readers for NCBI genes and gene regions (the transcript reader exists);
  - a conversion step for the layers G chooses to convert: intervals and points, alleles complemented on
    reverse-strand blocks, and what does not convert counted;
  - the conversions of uploads from Ssal_v3.1 and ICSASG_v2, and each SNP's Ssal_v3.1 position in the exports;
  - the new nf-core paths, and a fixture cut from the fSalSal1 data, as the trout fixture was;
  - in the portal: gene links to NCBI instead of Ensembl, the assembly's name in its texts, the models, the examples
    and the default locus;
  - tests and docs. Help and the tour name the assembly and show positions, so they change with the update.
- **G:** the questions below, the catalogue's vetting, and asking the makers of the data whose part is theirs: the
  panel, nf-RASQUAL, and AQUA-FAANG's orthology and genome alignment.

## Order of work

1. G's answers to #87-#93.
2. Start the long jobs at once, side by side:
   - the ChromBPNet training (its alignments first);
   - the public sites on fSalSal1 (re-called or converted);
   - the genome and the alignment of the two assemblies.
3. Meanwhile, the code, tested on the fixture and on AQUA-FAANG's files, and test builds on Orion of what exists.
4. Once the public sites exist:
   - the ChromBPNet scores and nulls, the motif scan and the flank keys;
   - nf-RASQUAL, if it is rerun.
5. The release build and the checks below. Then publish it, release a salmo-snp version that names it, and install
   that version's image on salmobase.

**The long pole is ChromBPNet:** 70 fold models trained again, then the nulls and the scores. The last run's figures
were about 664 GPU-hours for the scores and nulls of 1.58 million SNPs, 4.6 days on six GPUs, after the training. If
the panel is re-called, the scoring waits for its sites, which makes the panel the other long pole.

## Checks before it is published

- Every build's release checks (snpscore.release.check, prep/release_test.sh), and the eQTL benchmark line: the build
  stops on a fail.
- A comparison with the Ssal_v3.1 release:
  - each layer's rows and coverage side by side;
  - for the public SNPs that convert both ways, the tiers compared, with the differences explained by layer (new
    peaks, RefSeq genes, layers dropped or converted).
- The ChromBPNet effects of the same SNPs on the two assemblies, model by model. These should agree closely where
  the sequence around the SNP is the same.
- The known loci at their new positions, checked by G.
- The portal's smoke test, and every example, on the fSalSal1 release.
