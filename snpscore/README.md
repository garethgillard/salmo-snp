# snpscore

Annotates any Atlantic salmon SNP list against a release built by ../snpdata, and gives each SNP a tier; structural
variants (or any regions) are scored the same way by what they overlap (`snpscore sv`, "Structural variants" below).
Layers so far: AQUA-FAANG chromatin states (27 conditions; 21 before release 2026-11-20), genic region class and the coding consequence (VEP-lite),
Ensembl regulatory build, GERP constrained elements, blacklist, late-rediploidized (LORe) regions, nearest gene (with
description, expression per tissue, human and zebrafish ortholog names and its Ss4R duplicate), known variants within
35 bp (probe flank), allele frequencies (the public 504-fish panel, the Synchrosmolt parents), TF motif changes
(JASPAR 2024, in robust ATAC peaks), nf-RASQUAL caQTL/eQTL lead SNPs, genetic map position (cM), and the known-loci
catalogue. rs IDs (EVA release 9) place SNP lists that have only rs IDs or ICSASG_v2 positions. Each SNP gets a tier
from the rules in `src/snpscore/weights.yaml` (provisional until G agrees them): for all 27 conditions by default, as
the portal always counts them, or for a trait preset (`--trait`).
On top of that: assay designability QC, the public background pool, a benchmark against known loci, and GWAS summary
statistics (loci and fine-mapping with a functional prior). The panel designer, chip comparison and vendor exports are
the portal's (../snpportal/README.md).

## Quick start

```bash
pip install -e ".[test]"                         # the test extra adds pytest; the tests also need ../snpdata
R=~/.local/share/salmo-snp/releases/2026-11-05  # a downloaded release (`salmo-snp info`), or one built with snpdata
snpscore annotate my_snps.vcf.gz --release $R --trait maturation -o my_snps_annotated.parquet  # or .tsv
snpscore rsid rs863754587 --release $R           # Ssal_v3.1 and ICSASG_v2 position of an rs ID
snpscore pool --release $R --if-stale           # public background pool, a cache of the current weights: $R/pool/
snpscore benchmark --release $R -o $R/benchmark.tsv   # known loci; controls from the pool
snpscore benchmark --release $R --positives molqtl:ca molqtl:e --by-tissue -o $R/benchmark_molqtl.tsv
snpscore gwas sumstats.tsv --release $R --trait maturation -o gwas_out/   # loci.tsv, finemap.tsv
snpscore sv my_svs.vcf.gz --release $R -o my_svs_annotated.tsv   # structural variants, scored by what they overlap
python -m pytest -q                              # tests run on the small regions in ../snpdata/tests/fixture
```

The tier rules ship with the package (`snpscore.WEIGHTS`), so changing a weight needs no new release: rebuild the
pool (`snpscore pool`) and rescore.

## Input SNPs

`snpscore.formats.detect()` recognises the layout; `validation.json` records which one it found (`format`).

| Input | Read as |
| --- | --- |
| VCF (`.vcf`, `.vcf.gz`, a `##fileformat=VCF` line, or a `#CHROM POS ID REF ALT` header) | first 5 columns only; genotypes are never read |
| TSV/CSV/space-separated table with a header | header aliases: `CHR`/`Chromosome` -> `chrom`; `BP`/`Position`/`MapInfo`/`Physical Position` -> `pos`; `SNP`/`Name`/`Marker`/`rsid`/`Probe Set ID` -> `id`; `REF`/`A2`/`Allele A` -> `ref`; `ALT`/`A1`/`Allele B` -> `alt` |
| lines of `chrom pos [ref alt]` without a header | 2 columns = chrom pos, 3 = + id, 4 = + ref alt |
| PLINK `.bim` / `.map` | chrom, id, pos (and A1 -> alt, A2 -> ref) |
| BED (`.bed`, `.bed.gz`) | chrom, end -> pos, name -> id; only 1-bp intervals (others are rejected as `bad_pos`); `track`, `browser` and `#` lines skipped |
| Illumina-style manifest CSV | the `[Assay]` section: `Name`, `Chr`, `MapInfo`, and `SNP` `[A/G]` -> ref/alt |
| Axiom-style annotation CSV | `#%` lines skipped; `Probe Set ID`, `Chromosome`, `Physical Position`, `Allele A`, `Allele B` |
| a list of rs IDs (one per line, or a table whose id column holds rs IDs and that has no chrom and pos) | id; annotate places each through the release's `rsid.parquet` |

Columns named like `snpscore.RESERVED` (chrom, pos, id, ref, alt, p, log10p, beta, se, z, af, maf, n, a1, a2) keep their
name. Every other input column is kept as `in_<name>` (characters other than letters, digits and `_` become `_`; at most
50 such columns, the rest are dropped and listed in the report). `pos` must be a whole number (`100.5` or `2.9e7` are
rejected as `bad_pos`, not rounded). Manifest ref/alt are often not the genome's ref/alt and
manifest positions are often ICSASG_v2: the reference check below catches both.

Chromosomes may be named `25`, `chr25`, `ssa25` (any case) or by the chromosome's GenBank or RefSeq accession
(`HG993284.1`, `NC_059466.1`, with or without version; chromosomes 9, 11, 18 and 26 are `.2` versions in Ssal_v3.1:
HG993268.2, HG993270.2, HG993277.2, HG993285.2). `HG993277.1` is an older chromosome 18 sequence of another length
(84,482,589 bp, against 84,084,598): it is read as 18 with a warning in the validation report (layers.yaml
`aliases.extra`). Coordinates must be Ssal_v3.1, except that a row whose id is an rs ID is placed from EVA release 9:
- no chrom or pos: placed at the rs ID's Ssal_v3.1 position (`position_source` = `rsid`); not in the table, or on
  several Ssal_v3.1 lines: rejected as `unknown_rsid`
- pos equal to the rs ID's ICSASG_v2 position (and chrom its v2 chromosome, or a name the release doesn't know, e.g.
  `CM003303.1`) but not its Ssal_v3.1 one: moved to Ssal_v3.1 (`position_source` = `ICSASG_v2 <chrom>:<pos>` as
  given), alleles complemented where EVA's two placements are on opposite strands. EVA's Ssal_v3.1 positions are
  EVA's remaps of the older submissions.

`--from-assembly fSalSal1` (`lift_from="fsalsal1"`) does the same for fSalSal1 positions (chromosomes 1-29, ssa01, or
its GenBank OZ271732.1-OZ271760.1 and RefSeq NC_138291.1-NC_138319.1 names) through `liftover_fsalsal1.parquet` (in a release only once the alignment is run: postponed), made
from an alignment of the two assemblies (snpdata README "The fSalSal1 conversion"); the portal's TSV and Parquet exports
add each SNP's fSalSal1 position (`fSalSal1_chrom`, `fSalSal1_pos`) from `liftover_to_fsalsal1.parquet`.

With `--from-assembly ICSASG_v2` (`annotate(..., lift_from="icsasg_v2")`, ROADMAP I19), the positions are taken to be
ICSASG_v2 ones (chromosomes 1-29, ssaNN, chrNN, or the v2 GenBank and RefSeq accessions CM003279.1-CM003307.1 and
NC_027300.1-NC_027328.1) and converted through the release's `liftover_icsasg_v2.parquet`: collinear blocks of EVA's rs
IDs placed on both assemblies, so a position between two rs IDs that keep the same offset converts exactly
(`position_source` = `ICSASG_v2 <chrom>:<pos>`, alleles complemented on blocks of the other strand); a position outside
them is placed by its rs ID if it has one, else rejected as `liftover_unmapped`. The validation report's `liftover`
counts them.

With `--place-by-flank` (`annotate(..., place_by_flank=True)`, ROADMAP I18), the positions are taken to be on another
assembly, as in an ICSASG_v2 chip manifest: each row is placed by its flank sequence (a column `Flank`, `SourceSeq` or
`TopGenomicSeq` holding `LEFT[A/B]RIGHT`) where the 16 bases either side match a known variant site of the release's
`flank_keys.parquet` exactly, on either strand (alleles complemented when given on the other one; `position_source` =
`flank`); else by its rs ID as above (the `id` column, or an Axiom manifest's `dbSNP RS ID` beside its probe set id);
else it is rejected with the reason: `no_flank`, `flank_too_short` (fewer than 16 A, C, G or T bases next to the SNP
on a side), `flank_unknown_site` (no known site has those 32 bases, or several do) or `flank_genome_mismatch`.

Every upload checks itself, so a user's own manifest is its own acceptance check:
- against the genome (the one annotate reads, `genome_location`): each placement's whole manifest flank (all the bases
  given, e.g. Axiom's 35 a side), turned to the genome's strand, must equal the genome there base for base; IUPAC
  codes and N in the flank, and N in the genome, are skipped, and no mismatch is allowed (G, 2026-11-05, for now:
  DECISIONS #34). A flank whose 32 bases match a known site but whose outer bases differ (a duplicated region, e.g.
  the Ss4R duplicate) is not placed (`flank_genome_mismatch`), not by its rs ID either. A row its rs ID places that has
  a flank (one too short or at no known site) is checked the same way at the rs ID's site, on either strand, and
  rejected (`flank_genome_mismatch`) when they differ. With a remote genome, lists of over 2,000 placed markers are
  not checked (`genome` says why).
- against the rs IDs, when the input has them: the two placements are counted side by side. Where they disagree the
  row stays at the flank's position, and `position_source` says `flank; rs ID at <chrom>:<pos>` (the flank's wins for
  now, being checked against the genome: DECISIONS #36).

The validation report's `flank` block: `placed`, `complemented`, `missed` ({reason: rows} for the rows the flank did
not place; their rs IDs may still place them), `genome` (`checked`, or why not) and, with rs IDs, `rsid` (`same`,
`different`, `flank_only`, `rsid_only`, and `genome_mismatch`: rows their rs ID would place, but whose flank
differs from the genome there). `snpscore.placement.describe()` turns it into the sentences the CLI prints
and the Design panel's chip card shows.

Checking releases: `snpscore verify <release>` re-hashes every file against its SHA256SUMS (a damaged or edited file
is named); `snpscore diff <old> <new>` lists what changed between two releases, for a changelog.

## Annotate output

`snpscore annotate` (and `snpscore.annotate()`) writes one row per kept input SNP, in input order (TSV, or Parquet/CSV
by file extension): `chrom` (after aliases), `pos`, the other input columns, `position_source` (only when rows were
placed through rs IDs: `rsid`, `ICSASG_v2 <chrom>:<pos>` or NULL = as given), then the layer columns in layers.yaml
order, then:
- `known_locus` (id of the nearest catalogue SNP within `catalog.window` bp), `known_locus_dist`, and at its exact
  position `known_effect_allele` (in the input's alleles: complemented when only its complement is one of them) and
  `known_effect_note` (`alt`, `ref`, `alt, other strand`, `ref, other strand`, `not one of the input alleles`)
- with a genome: `genome_base`, `flank_gc`, `flank_repeat` (soft-masked share of the 35 bp either side) and `ref_check`
  (`ok`, `swapped`, `strand_flip`, `mismatch`, `not_snp`, `not_checked`: chromosome not in the genome, an N base, no
  alleles, or not in the sample of 200 SNPs checked when the genome is read remotely)
- with a genome, the assay designability QC (`snpscore.assay`, rules in the weights.yaml `assay` block, PROVISIONAL):
  `assay_flank` (35 bp + `[REF/ALT]` + 35 bp on the forward strand, all upper case: genome bases, neighbouring public
  variants as IUPAC codes (N for indels; KASP reads lower case as 'uncertain'), N past a chromosome end; alleles
  complemented for `strand_flip`, the public alleles when the input has none), `assay_gc`, `assay_repeat`
  (soft-masked share), `assay_homopolymer` (longest single-base run in either flank), `assay_n` (N bases in the
  71-mer), `assay_status` (`pass`, `warn`, `fail`, `not_checked`) and `assay_reasons` ('; '-separated, each a name
  then any numbers, NULL for pass). fail = a `fail_ref_check` value (mismatch, not_snp) or any N; warn = alleles on
  the other strand or unknown, GC outside `gc`, repeat share above `max_repeat` (0.9), a run longer than
  `max_homopolymer`, more than `max_flank_variants` public variants on both sides (one clean side is enough for Axiom;
  `flank_variants_per_side: false` counts both sides together), an A/T or C/G SNP whose flanks give no TOP/BOT strand
  (Illumina code 103), or a true `warn_flags` column (lore, blacklist, strand_ambiguous). not_checked = chromosome
  not in the genome, or a remote genome and more than 2,000 SNPs (`assay.REMOTE_MAX`; the reference check then uses
  the 200-SNP sample)
- with a genome and a `gff3_transcripts` features layer (genome local, or at most `assay.REMOTE_MAX` SNPs), the coding
  consequence (`snpscore.coding`, VEP-lite): `coding_consequence` (Sequence Ontology term as VEP writes it:
  `missense_variant`, `synonymous_variant`, `stop_gained`, `stop_lost`, `start_lost`, `stop_retained_variant`,
  `incomplete_terminal_codon_variant`, `coding_sequence_variant` (effect unknown), `splice_donor_variant`,
  `splice_acceptor_variant`; NULL outside CDS and splice sites), `coding_hgvsp` (3-letter: `p.Thr46Met`, `p.Thr46=`,
  `p.Lys352Ter`, `p.Met1?`, `p.Pro1?`, `p.Ter357ArgextTer?`), `coding_aa_pos` (Ensembl residue number),
  `coding_codons` (VEP style, `aCg/aTg`), `coding_transcript` (canonical, else longest CDS, else lowest id) and
  `coding_note` (`first of several alt alleles`, `alt allele from the public panel`, `alleles from the public panel` (a
  position only), `alleles unknown`, `alleles do not match the genome`, `not a SNP`, `genome base unknown`). Only SNPs whose `region_class` is CDS or splice_region are looked up; codons can span
  introns; swapped or strand-flipped alleles are turned to the reference first; splice donor/acceptor = the 2 intronic
  bases at internal exon ends, for SNPs in no CDS (a CDS hit on another transcript wins); any change to codon 1 is
  `start_lost`, also where the first codon is not ATG (as VEP). Checked against Ensembl VEP REST (release 116, same
  transcripts and canonical flags): 200/200 random public CDS/splice SNPs identical; 585/585 terms on an enriched sample
  (stop/start/splice, codons spanning exons, both strands, codon 1 of non-ATG starts, synthetic allele probes). VEP
  writes `extTerN` for stop_lost and `p.TerN=` for an incomplete terminal codon (here NULL). Ensembl numbers vgll3
  Met54Thr as Thr46Met (published residue numbers are Ensembl's + 8).
- `strand_ambiguous` (A/T or C/G; if the input has `ref` and `alt`)
- `tier` (1 best to 4), `tier_score`, `tier_evidence`, and `tier_terms`
  (`LIST(STRUCT(term VARCHAR, weight INTEGER))`: the weights.yaml terms that fired) for the `--trait` preset (default
  `all`). `snpscore.scored()` recomputes the tier columns for another preset.

Next to the output, `<stem>.validation.json` and `<stem>.rejects.tsv`:
- validation.json: `format`, `rows_read`, `snps_kept`, `rejected` ({reason: rows}), `unknown_chromosomes` (top 10
  names and rows), `aliases_applied` (from, to, rows), `alias_warnings` (from, to, rows, message; only when any),
  `rsid` (`placed`, `moved_from_icsasg_v2`, `alleles_complemented`, `unknown`; only when the input has rs IDs and the
  release has rsid.parquet), `duplicates_merged`, `indels`, `multiallelic`, `columns_renamed`,
  `columns_dropped`, `ref_check` ({value: rows}), `ref_check_sampled`, `assembly` (`verdict` ok / warning / not_checked,
  `checked`, `mismatch_or_flip_share`, and a `message` when (mismatch + strand_flip) / checked > 10%: probably
  ICSASG_v2 coordinates or the other strand), `assay` ({assay_status: rows}), `assay_reasons` ({reason: SNPs} over
  the warn and fail SNPs, by name without the numbers (`assay.breakdown`), most frequent first; a SNP counts once per
  reason), `coding` ({consequence: SNPs}) and `coding_notes` ({note: SNPs}).
- rejects.tsv: `row` (1 = first SNP row of the input), `chrom`, `pos`, (`id`, `ref`, `alt`), `reason`
  (`missing_chrom`, `unknown_rsid`, `bad_pos`, `unknown_chrom`, `duplicate`: same chrom, pos, ref, alt as an earlier
  row, after rs placement; with `--place-by-flank`, the flank's reasons above).

Problems with the input raise `snpscore.InputError` (a ValueError) with a message that is safe to show: no SQL, file
paths or input lines. DuckDB runs in a sandbox (`snpscore.connect(read_dirs, write_dir, threads=2,
memory_limit='2GB')`): it can read only the input's folder, the release and the output folder, write only the output
folder (which is also where it spills; a connection without write_dir never spills, so a query over memory_limit
fails rather than writing rows to DuckDB's default `.tmp`), and has no network or extension loading. Lists over
250,000 SNPs are written in input order through sorted Parquet parts in the output folder (hidden, removed
afterwards), so the 1.6M public sites annotate within the 2 GB. A list longer than `chunk_size(memory_limit)` SNPs
(1M at the portal's 2 GB, 333,333 at 1 GB, 2.3M at the command's 4 GB: a part needs about 0.5 GB, then 1.5 GB a
million SNPs) is read and checked whole, then annotated in parts of even size, each a run of the input's order written
to a hidden Parquet file beside the output, and the parts are joined in order (G, 2026-12-01). The output and the
report are those of one go (tests/test_snpscore.py); the memory stays that of a part, whatever the list's length: at
2 GB, 5M public SNPs in 11 minutes and 2.1 GB at the most, where 4M in one go ran out of memory joining the layers; at
1 GB, 1M in 145 s and 1.1 GB.

A SNP at 1-based `pos` is inside an interval when `start < pos <= end`.

## Tiers

`tier_score` adds up the weights in `weights.yaml` (G's, 2026-11-26 and 2026-12-08) for each kind of evidence a SNP
has: an active chromatin state in a condition of the preset (`active`), active only elsewhere (`active_elsewhere`), a
weak state (`weak`), a CDS change to the protein or of unknown effect (`coding`), a synonymous CDS change or stop
retained (`synonymous`; a weights.yaml without the key falls back to the coding weight), splice region, UTR, a GERP
constrained element or a pike CNE (`constrained`), sequence that aligns to northern pike (`pike`), an Ensembl
regulatory feature where AQUA-FAANG has no peak (`regbuild`), a TF motif one allele makes and the other breaks inside
a robust ATAC peak (`motif`), and a predicted allele effect (`chrombpnet`, below). Two terms are listed in
`tier_terms` and `tier_evidence` with weight 0, shown and not counted: an nf-RASQUAL molQTL lead (`molqtl`) and
`summit`, a SNP within `summit.max_distance` bp of an ATAC summit whose rank among its condition's peaks is at least
`summit.min_rank` (the `summit` block of weights.yaml; `summit_distance`, `summit_signal`, `summit_rank` and
`summit_condition` are in the output whatever the rule; 0 until allelic imbalance tests it, G 2026-12-08).

A score layer (../snpdata/README.md: format `variant_scores`, one model, or `variant_score_set`, several side by side)
counts through the `variant_scores` block: `<layer>: {percentile: p, min_score: s}` (either may be left out; a bare
number is a percentile) with a weight of the same name under `weights`, and a SNP counts when its percentile in the
layer's reference set is at least p and its score at least s. A set counts once when any of its models meets the rule,
and `tier_evidence` names the model with the largest score among those that do and how many do ('chrombpnet
late_somitogenesis 0.74 (3 of 14 models)'); one model of a set is `<set>_<model>` (`chrombpnet_gill`), for rules
that count it alone. The shipped rule (G, 2026-12-08, DECISIONS #53): `chrombpnet: {min_score: 0.5}`, weight 1, so
1 point when any of the 14 ChromBPNet models predicts a change of accessibility of at least 0.5 in |log2 fold change|
(the mean of its five fold models), whatever the rank: 0.11% of the public pool has it, and among SNPs inside peaks
3.1% of caQTL leads against 0.8% of their matched controls (odds ratio 3.4 to 3.9; docs/SCORING.md section 6). Only a SNP the layer scored can have it (with alleles, or
a SNP without alleles at a scored site); an SV never does, so a 1-bp SV scores as a SNP at that base except for this
term (tests/test_sv.py). `tier_evidence` names the coding consequence
('missense p.Thr46Met', 'synonymous p.Thr46=', 'splice donor'), or 'CDS' / 'splice region' when it was not computed.
Tiers are score cut-offs. A preset is a list of condition
prefixes (e.g. `maturation: [Brain, Gonad]`). The shipped weights are whole numbers, so `tier_score` is an integer; a user's own rules may use one decimal place
(G, 2026-11-26), summed in tenths so the cut-offs compare exactly, and `tier_score` is then a number with one decimal.
Conservation counts its highest evidence, not a sum (G, 2026-11-26): `constrained` is a GERP element or a pike CNE
(the `cne` layer), once if both, and `pike` counts only where neither is. Layers
marked `synthetic: true` never count. The blocks G has still to confirm are listed under `provisional` in weights.yaml
and the manifest (the summit rule's distance and rank, assay, design, finemap, priors); "Biology decisions" in
../AGENTS.md has the rest.

## Structural variants

`snpscore sv SVS --release R [--trait T] -o OUT` (`snpscore.annotate_svs`, `src/snpscore/sv.py`) scores structural
variants, or any genomic regions, the way annotate scores SNPs, except for what needs a single base: each SV gets the
evidence of everything it overlaps, and its tier comes from the same weights.yaml rules (`score.scored`, unchanged), so
each kind of evidence counts once however many elements an SV overlaps, and an SV of one base scores exactly as a SNP
without alleles at that base (tested).

Input (`sv.detect`; `validation.json` `format`):

| Input | Read as |
| --- | --- |
| VCF of SVs | CHROM, POS, ID, REF, ALT and INFO's END, SVLEN and SVTYPE (genotypes never read). A symbolic allele (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`) or sequence alleles sharing a first base start after that padding base: `pos` = POS + 1, `end` = END (else POS + SVLEN, else POS + length(REF) - 1). Insertions and breakends (`<INS>`, `N[2:3000[`) are the two bases of their junction, POS and POS + 1. Without SVTYPE the type comes from the allele (`<DEL>`) or the allele lengths (DEL, INS, SNV, MNV) |
| BED (`.bed`, `.bed.gz`) | chrom, 0-based start, end, name (id); a zero-length interval is an insertion point (its junction) |
| table with a header (TSV/CSV/spaces) | `chrom` (CHR, Chromosome, seqnames), `start` (Pos, Position, Begin, chromStart), `end` (Stop, chromEnd) or `svlen` (Length, Size) instead of end, optionally `id` (Name) and `svtype` (Type: DEL, DUP, INV, INS, CNV, BND, or deletion, duplication, ...); 1-based and inclusive. Other columns are kept as `in_<name>` |
| lines without a header | `chrom start end [type] [id]`, or `chrom:start-end [type] [id]` (commas allowed), 1-based and inclusive |

Rejected rows (`rejects.tsv`, with `start`, `end` and `svtype` as read): `missing_chrom`, `bad_pos`, `bad_end` (no
end or length, or an end before the start), `unknown_chrom`, `duplicate` (same chrom, pos, end and type).

Output, one row per kept SV in input order: `chrom`, `pos` (first base), `end` (last base), `length` (end - pos + 1:
the bases of the reference the SV spans; 2 for an insertion), `svtype`, `id`, `svlen` (the input's stated length,
when it has one: an insertion's inserted bases), the input's other columns, then per layer:
- `chromatin`, `peaks` (robust ATAC peaks overlapped) and `chromatin_<condition>`: per condition the strongest state of
  the peaks the SV overlaps (weights.yaml active_states in their order, then weak_states, then any other state)
- `region`, `region_class` (the first of the layer's `classes` the SV overlaps: CDS, splice region, UTR, non-coding
  exon, intron) and `region_classes` (all it overlaps, in that order)
- `genes` (the genes it overlaps, names else ids, by start), `n_genes` and the `gene_*` columns of the gene it overlaps
  most (`gene_distance` 0), else of the nearest gene within max_distance of either end; the gene-keyed layers
  (orthologs, Ss4R, expression) follow that gene
- other interval layers: `<layer>` = any overlap; a number column its largest value (`gerp_score`), text the distinct
  values (at most 10: `regbuild_type` 'enhancer, promoter'); an interpolated layer (the genetic map) at `pos`
- `summit_*`: the highest-ranked ATAC summit inside the SV (`summit_distance` 0), else the nearest within 500 bp of
  either end; `pike` = it overlaps sequence aligned to pike
- `molqtl` and its columns for the nf-RASQUAL lead SNPs inside the SV (count, tissues, kinds, best BF, features)
- `known_locus`, `known_locus_dist`: the nearest catalogue entry within `catalog.window` of the SV (0 inside it;
  catalogue rows with `start` and `end`, such as its structural variants, by their extent)
- the tier columns. The regbuild term counts only for SVs that overlap no AQUA-FAANG peak, as for SNPs.

Left out, as they need one base and its alleles: the sequence and assay checks, coding consequences, motif changes,
public allele frequencies, flank-variant counts and per-variant scores. Overlaps are one IEJoin per layer on
genome-wide coordinates (chromosome k at k x 10^10): 100,000 SVs, some of them Mb long, annotate in about 25 s with 2
threads and 2 GB. What is provisional (G to confirm; DECISIONS #55): inversions and translocations scored over their
whole span rather than at their breakpoints, and the strongest state per condition.

## Public background pool

`snpscore pool --release R [--sites aquafaang12|panel] [--background VCF] [--assay] [--if-stale]`
(`snpscore.pool.build_pool`) annotates public sites taken from the release itself, or the sites of a VCF. By default
(`--sites panel`, `snpscore.pool.SITES`; G, 2026-11-21, DECISIONS #15) it takes the common ones, with a public MAF of
at least the panel designer's `design.min_maf` (0.05), because the designer picks its candidates from the pool: for
salmon the 3,436,671 such sites of the 504-fish panel's 7.6M, on all 29 chromosomes; above `MAX_SITES` (4,000,000) an
even sample, the same sites every time (rainbow trout: 3.37M of its 13.5M). `--sites aquafaang12` takes the 1.6M
sites of the 12 AQUA-FAANG fish's VCF instead, the pool until 2026-11-21 (only 70 on chromosome 10, none past 105 Mb
on chromosome 1). Annotation runs in parts of whole chromosomes of at most `CHUNK` (1.5M) sites, so 4 GB is enough:
release 2026-11-20 takes about 80 s with 4 threads (85 MB). The sequence step (reference check, assay QC and coding
consequences) runs whenever the release's genome is on this computer (G, 2026-11-26: the pool needs coding
consequences so that the synonymous weight applies to it as to uploads); `--no-sequence` leaves it out, `--assay`
runs it even with a remote genome. It writes, under `R/pool/`:
- `pool.parquet`: the annotate columns (tiers for the `all` preset), then `tier__<preset>` and `tier_score__<preset>`
  for every preset in weights.yaml (wide, one row per site, in genome order).
- `background.json`: `n_sites`, `rows_read`, `rejected`, `release`, `created`, `source`, `assay_checked`, `seconds`,
  `weights_sha256`, `snpscore_version` and `sites_rule` (`stale()`: no pool, or one made for another release version,
  other weights, another snpscore or another site rule; `--if-stale` builds only then, as `salmo-snp download` and
  `serve` and the NREC deploys do);
  categories as {key: {`n`, `share`}} whose shares sum to 1: `tiers` {preset: {tier}}, `region_class` (NULL =
  `intergenic`), `maf_histogram` (public MAF in bins of 0.05, `0.00-0.05` ... `0.45-0.50`), `assay_status` (with
  `--assay`); independent shares (share of sites): `active_by_condition` {condition: share with an active state},
  `flags` {chromatin, regbuild, gerp, pike, blacklist, lore, public_af, strand_ambiguous}; `assay_reasons` (with `--assay`)
  {reason: {`n`, `share`}}: warn and fail reasons by name as in validation.json, share = of all sites.

## GWAS summary statistics and fine-mapping

`snpscore gwas SUMSTATS --release R --trait T -o OUT` (`snpscore.gwas.run`) reads GCTA-fastGWA, PLINK2 `.glm`, regenie,
BOLT-LMM, GEMMA or any table with a chromosome, a position and p (or LOG10P, z, or beta and se), annotates the SNPs
like any list, and writes into OUT: `sumstats.parquet` (as read), `gwas.parquet`, `gwas.json`, `result.parquet`,
`loci.tsv` and `finemap.tsv`.
- Reading (`detect`, `read`, `prepare`): one SQL pass derives `z` and `neglog10p` (-log10 p, parsed as text so
  `1e-400` gives 400), recovers z from p for p-only rows (`z_from_p`), keeps only additive tests, drops unplaced
  scaffolds and duplicates (counted in `gwas.json` `dropped`). A `# SYNTHETIC` first line marks the file synthetic.
- Harmonisation (`attach`): the statistics join annotate's rows by the sumstats row (`in_row`, written by `prepare` and
  dropped from result.parquet afterwards), so rows annotate moved from ICSASG_v2 by their rs ID keep their statistics
  at the Ssal_v3.1 position; alleles (as annotated) are turned to the Ssal_v3.1 reference (genome base, else the public
  12-fish site); a swap flips beta, z and af. `gwas.parquet`: `file_row_number, row, chrom, pos, id, ref, alt, beta,
  se, z, z_from_p, neglog10p, af, n, harmonised` (`ok`, `swapped`, `strand_flip`, `strand_flip_swapped`,
  `unchecked`, `mismatch`, `not_snp`, `no_alleles`) and `harmonised_by` (`genome`, `public sites`).
- `gwas.json`: `format`, `rows_read`, `kept`, `dropped`, `unknown_chromosomes`, `with_beta_se`, `z_from_p`,
  `lambda_gc`, `max_neglog10p`, `n_significant`, `trait_sd_estimate` (median se x sqrt(2 N af (1 - af)), as coloc
  estimates sdY; NULL without se, N and af), `synthetic`, `harmonised`, `annotated`; after `run`, `finemap` (the
  settings used, with `trait_sd_source`) and `warnings`.
- Analysis on any table with those columns plus the tiers: `lambda_gc`, `manhattan` (thinned below p 0.01), `qq` (by
  tier, region or active state), `clump` (greedy distance clumping into loci) and `finemap`: Wakefield approximate
  Bayes factors with V from se (or 1/(2N af(1-af))) and W = prior_sd^2, under a uniform prior and a functional prior
  proportional to exp(functional_lambda x tier_score); posterior inclusion probabilities per locus window and 95%
  credible sets. No LD is used.
- Defaults (`snpscore.gwas.DEFAULTS`, overridden by the weights.yaml `finemap` block, PROVISIONAL): prior_sd 0.2,
  functional_lambda 0.5, coverage 0.95, significant 5e-8, suggestive 1e-5, window 1 Mb, trait_sd 1.
  `settings(weights, report, **changes)` replaces trait_sd with the report's `trait_sd_estimate` when there is one (W is
  on the SD scale: betas in phenotype units with trait_sd 1 make every Bayes factor about 1) and records where it came
  from (`trait_sd_source`); `trait_sd_implied(report, cfg)` gives the estimate when the trait SD used differs more than
  2x (`TRAIT_SD_RATIO`) from it (else None), `trait_sd_warning(report, cfg)` the same as a sentence. Pass the settings
  to `export.methods_text(..., finemap=cfg)` (or `bundle_zip` meta `finemap`) for the fine-mapping paragraph.
- `python prep/make_synthetic.py gwas [--scale fixture|dev]` writes `gwas_maturation_SYNTHETIC.tsv` (+ `.fastGWA`,
  `.glm.linear`, `_ponly.tsv`, `_truth.tsv` with the planted causal SNPs and lambda) over public sites; the same seed
  gives the same files.

## Benchmark

`snpscore benchmark --release R [--positives FILE|molqtl[:ca|e][:Tissue] ...] [--by-tissue] [--background FILE]`
(`benchmark.benchmark_sets`) draws 10 controls per positive from the background (default `R/pool/pool.parquet`, else the
public 12-fish VCF), matched on distance to the nearest gene (6 bins) and public MAF (0.05 bins; positives without a
public MAF on distance only), seeded, never at a positive's position. Tiers and evidence terms are recomputed for the
trait (a one-tissue molQTL set uses that tissue's preset). Rows: every shared boolean layer, each weights.yaml evidence
term (`evidence = <term>`), `region_class = <class>`, `<*_consequence> = <value>` (when the background has it: pool
`--assay`) and `tier <= N`, with the share of positives and controls, enrichment, and 95% intervals (Wilson for shares,
Katz log for the enrichment; approximate, as controls are stratified). Columns: set, trait, feature, positives,
controls, share_pos, share_ctrl, enrichment, hits_pos, hits_ctrl, share_pos_low/high, share_ctrl_low/high,
enrichment_low/high, after '#' provenance lines. caQTLs share the AQUA-FAANG ATAC data with the chromatin layer, so
their chromatin enrichment is partly circular; eQTLs are the fairer test; leads come from 12 fish (winner's curse).
With the eQTL set (`molqtl:e`) the output ends, and the TSV's head says, `v0.1 check (DECISIONS 4b): tiers 1-2 at ...
eQTL lead SNPs, enrichment X (95% low-high): pass` when the lower bound is above 1 (G, 2026-11-26), else `FAIL`;
snpdata/prep/build_release.sh stops on a fail.

Positive sets:
- `../snpdata/catalog/known_loci.tsv` (the release catalogue): 40 rows (39 published SNPs and the sdY gene region) across 8 traits, from
  the verified 2026-10 research catalogue (36 rows; docs/RESEARCH.md section 2), the earlier six6_lead_2022, and the three
  chromosome 14 'hubsmolt' SNPs of the Synchrosmolt preprint (Saitou et al. 2025, Fig. 4; added 2026-10-20). Positions
  are Ssal_v3.1 through EVA release 9 rs IDs, flank matches (`prep/lift_icsasg_v2.py`) or the paper; `caveat` flags
  the inferred ones. bco1l rs863785818: A on the + strand = red flesh (the paper's T, other strand). vgll3 Met54Thr is
  T46M on Ensembl's ENSSSAT00000230965 (aCg/aTg): the published residue numbers are Ensembl's + 8 (Asn323Lys is
  N315K there); labels keep the published numbering. Rows are still to be vetted by G.
- nf-rasqual caQTL/eQTL lead SNPs (`molqtl`, `molqtl:ca`, `molqtl:e`, `molqtl:e:Gill`, ...): the release `molqtl` layer
  (BF < `max_bf` 0.1, PROVISIONAL); the molqtl row itself is left out (true for every positive).

