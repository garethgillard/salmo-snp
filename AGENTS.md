# salmo-snp: notes for people and their AI assistants

Functional SNP scoring for Atlantic salmon (Ssal_v3.1) and rainbow trout (USDA_OmykA_1.1; G, 2026-11-12): public
annotation data, a scoring engine and a web portal.
Owner: NMBU; maintainer Gareth Gillard (G). The repository is public on GitHub (G, 2026-11-10); licence: PolyForm Noncommercial
1.0.0 (LICENSE); contributors accept CLA.md (CONTRIBUTING.md).
Each folder has its own AGENTS.md (CLAUDE.md imports it). docs/TRACKER.md says what's next.

## Layout
- `snpdata/`: collects the public sources and builds a versioned release (Parquet tables, manifest.json, tracks.yaml,
  the known-loci catalogue): `snpdata fetch`, `snpdata build`, `snpdata tracks`. Its README's "Release format" is the
  contract with the other two. One layer registry per species: `layers.yaml` (salmon), `rainbow_trout/layers.yaml`.
- `snpscore/`: scores a SNP list against a release (`snpscore annotate`), structural variants by what they overlap
  (`snpscore sv`), plus `rsid`, `pool`, `benchmark` and `gwas`.
  The tier rules (weights.yaml) live here, not in the release.
- `snpportal/`: the Django web portal; reads a release and calls snpscore. `snpportal/lib/` holds its plain-Python
  parts (locus data, panel design, exports, the track registry; `python -m snpportal.lib.cli panel|export|compare`).
- `docs/`: TRACKER (what's next, then what's built), DECISIONS (questions for G, with options and a recommendation),
  ROADMAP (the spec of every roadmap item), LICENSING (the licences, the CLA, commercial permission, third-party
  data and software), SCORING (how other projects score variants, and the options for our starting point), CHROMBPNET
  (the brief of the ChromBPNet repository), MISSENSE (the plan of the missense effect score), FSALSAL1 (the plan of
  the update to the fSalSal1 assembly: one release with every layer made there, layer by layer), ORION (building the
  releases on Orion and hosting them on salmobase: the brief for the chat there, starting with the next build's plan
  and the steps of a build), SALMOBASE (installing and updating the portal on the salmobase server: the same chat's
  brief); for reference: RESEARCH (the source research of 2026-10-06) and SIMPLIFY (the simplification plan of
  2026-10-07, built).
- `tools/`: check.sh (what CI runs), user_install_test.sh (a new user's install), get_data.sh (the data for real use),
  smoke.sh (one test of a running portal: its health page, and every example scored through the job queue),
  cloud_setup.sh (cloud sessions).

## Plan (G, 2026-10-28)
1. One repository, three folders. snpdata builds a release once; it is published as static files on Apache, beside
   salmobase in its own folder. snpscore only scores and can change without touching the rest. snpportal is the website.
2. Dependencies point one way: snpdata -> snpscore <- snpportal (snpscore's tests build their fixture release with snpdata).
3. Scoring rules stay out of the release: weights.yaml lives in snpscore, and whatever depends on the weights (the
   public pool's tiers, `snpscore pool`) is a cache built from the release, rebuilt after a weight changes.
4. The local install is the main product (G, 2026-11-03): users install from this GitHub repository and run the
   portal on their own computer, safe for industry SNPs. `pip install "salmo-snp[chrombpnet] @
   https://github.com/garethgillard/salmo-snp/archive/v<version>.zip"` in a conda environment or a venv made with
   Python 3.12 by name (G, 2026-12-12, "The local install's steps" below. G, 2026-11-29: "just be the repo, not sub
   directories": the root's pyproject.toml builds one package, salmo-snp, with snpscore's and snpportal's packages;
   the folders keep their own for installing one alone), `salmo-snp download` (a release snapshot and the genome,
   every file checked), `salmo-snp serve` (127.0.0.1 only; `SNPPORTAL_LOCAL`: results kept in the platform data
   folder until deleted, never expired, pages say so; it downloads the data it lacks first, from the version after
   0.2.0), `salmo-snp info`. snpscore installs alone for pipelines; snpdata is only for whoever builds releases. The
   README's "Run it on your own computer" is the user guide; tools/user_install_test.sh is that path as a test (CI).
   Where it runs:
   - development: clone, `conda env create -f environment.yml` (conda-forge only), editable installs;
   - salmobase (the live installation, being prepared: G, 2026-11-25): the portal behind salmobase's Apache at
     /snp/ (not merged into its Django), as a container of its own on salmobase's Docker network, reading the
     published data where it is on the server (`SNPSCORE_SALMOBASE`: its datafiles folder); installed and updated
     by the chat on Orion (docs/SALMOBASE.md);
   - breeding companies and everyone else: the local install.
   Docker and bioconda only wrap the package. Nothing depends on Docker-only features.
5. The data is hosted online (salmobase or any static web server) as one folder: releases/<version>/ (the snapshot
   `salmo-snp download` fetches, with SHA256SUMS), releases/latest.json, and with `snpdata publish --raw` raw/ (the
   input files, genome included, that `snpdata fetch --mirror` rebuilds from). Since 2026-11-25 it is
   https://salmobase.org/datafiles/datasets/salmo-snp (serve.py DATA_URL; docs/ORION.md "Hosting on salmobase").
   Releases are versioned apart from the code; each salmo-snp version names the one it expects (serve.py RELEASE). A
   copy of the folder on a disk works the same (`--from <folder>`), for computers without internet. Fetching public
   data at given locations (AQUA-FAANG signal for a viewed region) is
   fine; users' SNPs and results are never sent or stored online. Never edit a release by hand: rebuild it
   (snpscore.release.check refuses damaged ones).
6. GitHub: branches and pull requests; tests on every pull request and push to main; G reviews biology files
   (CODEOWNERS); a merge to main deploys nothing: a vX.Y.Z tag, which G pushes, builds the wheels and the Docker
   image as a GitHub Release (the image also on ghcr.io), and the chat on Orion installs that image on salmobase
   when G says so.

7. Species (G, 2026-11-12): a release is for one species and assembly. From the builds of 2026-11-26 every release
   is named <species>-<assembly>-<date> (G, 2026-11-26: "add salmon genome name to the salmon one ... the genome
   version ... consistant between salmon and trout ... atlantic and rainbow in the name"): atlantic_salmon-Ssal_v3.1-
   2026-11-26 and rainbow_trout-USDA_OmykA_1.1-2026-11-26 (`snpdata name`); the earlier releases keep their names
   (2026-11-25, trout-2026-11-25). Code never reads the species from a name: the manifest's `species` block
   (layers.yaml: key, name, latin, prefix, the browser's example locus, the pages' wording, samples, searches) says
   which. The portal's species bar (top right; a cookie, so it works on a server too) picks the species: new lists are
   scored against that species' release (serve.py RELEASES names one per species), while results, panels and saved
   projects keep the release they were made with. The pages are written for salmon; `jobs.wording` is the one place
   that turns them into another release's (assembly, older assembly, number of conditions, chromosome names, and the
   release's own pairs). Adding a species: a folder with layers.yaml and tracks.yaml, a fixture, an entry in RELEASES.
   The data build is per species, the serving is one thing (G, 2026-11-14): `snpdata fetch` and `build` run once for
   each species and make that species' release files; one portal (one install, one image) serves
   every release it holds, and the species bar switches between them.

## Rules
- Never commit breeder data (genotypes, GWAS results, array manifests): not in fixtures, tests or docs either.
  `data/`, `release/` and results folders are never committed. Never edit files in snpdata/data/raw by hand.
- Keep it small: few files, little code, readable over clever. Don't add tests for every edge case.
- Dependencies: duckdb and pyyaml (plus Django for the portal). Ask G before adding any. No pandas. Optional, for
  the SNP card's Predict button only (G asked for it, 2026-11-25): numpy and onnxruntime, the `chrombpnet` extra of
  salmo-snp. The base install and everything else run and are tested without them.
- Versions (G, 2026-11-04: the newest that suit): Python 3.11 or newer (`requires-python`; 3.10 reached its end of
  life on 2026-10-01; CI, the Docker image and cloud sessions run 3.12), Django 5.2 LTS (fixes to 2028-04-30; 6.x needs
  Python 3.12), DuckDB 2 (`duckdb>=2.0,<3`). The pyproject.toml files are the one place they are set: CI, deploys
  and cloud sessions install the newest versions those allow. DuckDB 2: SQL list lambdas are `lambda x: ...` (not
  `x -> ...`), and a half-read result blocks its connection: on a shared connection (`duckdb.sql`, `duckdb.execute`)
  use `fetchall()`, not `fetchone()`.
- Assembly Ssal_v3.1, chromosomes named "1"-"29" (as AQUA-FAANG and Ensembl); rainbow trout USDA_OmykA_1.1, "1"-"28",
  "30"-"32" and "Y" (the Arlee line has no 29; layers.yaml `chromosome_names`). Layers use BED coordinates; SNPs use
  1-based `pos`; a SNP is inside an interval when start < pos <= end.
- Changes go through pull requests. Anything touching the biology files (CODEOWNERS lists them) needs G's OK in the
  chat before it is merged.

## Biology decisions belong to G
Don't invent thresholds, weights, "active" state definitions or trait-to-tissue mappings. Ask, then record the answer below (and in docs/DECISIONS.md).

Decided:
- Repository and deployment (2026-10-28): see Plan above. Licence: PolyForm Noncommercial 1.0.0 (commercial use only
  with permission). Ownership and contributions (G, 2026-11-09): copyright NMBU (LICENSE); invited collaborators
  contribute by pull request and accept CLA.md once (a licence grant: they keep their copyright, NMBU may license the
  project with their work on any terms), checked by the `cla` workflow; CONTRIBUTING.md says how. CLA.md in force
  (G, 2026-11-10). The `cla` workflow's Actions policy (G, 2026-12-11): since 2026-12-02 GitHub blocks
  `pull_request_target` in public repositories unless an Actions policy allows it (the workflow's runs ended in
  `startup_failure`, with no job, from 2026-12-07), so a repository policy (Settings > Actions > Policies, Active)
  allows `pull_request_target` and `issue_comment` for `.github/workflows/cla.yml` alone. Both are needed: an event
  rule is an allowlist, and a contributor's signing comment runs on `issue_comment`. The workflow stays on
  `pull_request_target`, as a fork's pull request gets a read-only token on `pull_request`. A blocked run's
  annotation (on its run page) says what stopped it: "GitHub restricts `pull_request_target` on public repositories by
  default" means no policy applies to the file (check that it is Active and targets `.github/workflows/cla.yml`); a
  policy's own block names the event and the workflow file.
- Primary element set: AQUA-FAANG per-condition ChromHMM states (Ensembl regulatory build may be added as a second layer).
- RNA-seq strands (2026-10-08): the trackhub's '.forward' files are the + strand (checked at vgll3: 16x the reverse
  files' reads over the gene).
- Sperm ChIP is ignored (2026-10-08; salmobase answers 403 for its files).
- No Bgee expression in the locus browser (2026-10-08); the release keeps bgee.parquet (Bgee 16.0, bgee.org, Ssal_v3.1
  ids; salmobase's copy is 15.2 on ICSASG_v2) for a gene card later.
- No phenotypic traits in the portal (2026-10-09): it names sample conditions only (tissues, maturity, sex, embryo
  stages), never maturation, growth and so on; users map conditions to traits themselves. weights.yaml presets stay as
  snpscore's CLI names and the portal's cache of precomputed condition sets (to rename to tissue names later).
- All conditions (2026-10-11, replaces 'Trait = Active in'; by default since 2026-11-26, see the Focus under "Your own
  tier rules" below): the portal's tiers count all 27 conditions (21 until release 2026-11-20: see the AQUA-FAANG 2026 entry
  below) (Table, card, Overview, GWAS functional prior, gene page, variant page). The Table only filters after scoring:
  its Chromatin column filter keeps SNPs in a robust ATAC peak (or an active state) in at least one chosen condition
  (tissues, maturity, sex) and changes no tier, Overview or card. One SNP's card opens in the Table's drawer.
- Conditions in the tier rules (G, 2026-11-28: "In the evidence weights, both on the score page and the table page of
  results, we need to have the option of selecting which biological condition we wish to have the function states
  count. Similar to the column filter of the chromatin column."): the Tier rules mixer's Focus (below) chooses tissues,
  then a maturity and a sex, as the Table's Chromatin filter does; all conditions by default. With a maturity or sex
  the job's presets.all holds the condition names, else the tissues. Claude's choices, PROVISIONAL (DECISIONS #78,
  #79): a focus alone keeps the standard cut-offs; maturity and sex narrow head kidney and the embryo stages to
  nothing, as the Table filter does.
- Public site (2026-10-12): the portal runs openly (no password), on an NREC VM until 2026-12-11 and on salmobase
  next, so the molQTL rows and the 504-fish allele frequencies are shown publicly. Redistribution of both (the releases, the test fixture, the public
  repository) is agreed with their authors, G's colleagues (G, 2026-11-10).
- TF motifs (2026-10-19): JASPAR 2024 CORE vertebrates non-redundant (879 motifs, the set SalMotifDB v2 uses), scored
  ourselves in pure Python (no FIMO). +1 (weights.motif) when, inside a robust ATAC peak, one allele matches a motif at
  p < 1e-5 and the other doesn't, with at least 4 bits between them (about 15% of in-peak public SNPs; at FIMO's
  p < 1e-4 76% would score). SalMotifDB data (promoter hits, TOBIAS footprints) only with the authors' files and
  permission: its robots.txt disallows the API.
- Hubsmolt known loci (2026-10-20, G asked): the chromosome 14 hub SNP ssa14_50815335 and its two high-LD cis-eQTL SNPs
  (ssa14_50820817, ssa14_50852463) from the Synchrosmolt preprint (Saitou et al. 2025, Fig. 4) under smoltification;
  the paper gives no alleles, so the hub SNP's effect allele (A) is the Synchrosmolt parents' minor allele (caveat says so).
- Synchrosmolt (2026-10-19): the parents' frequencies only (the offspring were imputed from them). From the next
  release (G, 2026-11-24) the parents' whole-genome set, 112 fish and 3,993,949 SNPs, replaces ENA PRJEB114348's 108
  fish and 411,908 SNPs; it isn't online, so layers.yaml reads it as `local` (snpdata/README.md), and its frequencies
  may be published (G, 2026-11-24). The CGD Axiom VCF (PRJEB107807) waits: its positions are not Ssal_v3.1
  (snpdata/README.md "Not added").
- Industry users (2026-11-04): the plan is ROADMAP.md "Push 3" (I1-I20; boxes in TRACKER step 9), in G's order: ready
  to hand over (I1-I6), chip design (I7-I14), variant scores (I15-I16, G's DeepFARM and CADD-like data), genomes later
  (I17-I20). One user per install, who shares results as files: no accounts, no shared server (on hold). Chip tools
  serve Thermo Fisher Axiom first (G's guess for Norwegian aquaculture; to confirm), then Illumina and KASP. Genome
  comparison is on hold until G has asked the users.
- Chip placement by flank (I18; G, 2026-11-05: Claude's recommendations for now, on the safe side; DECISIONS #34, #36
  stay open, under Open below): flank keys from the 504-fish panel's sites; a placement's whole flank must match the
  genome exactly (IUPAC and N skipped), else it is not placed, not by its rs ID either, and a row its rs ID places
  must agree the same way at the rs ID's site when it has a flank (either strand); where the flank and the rs ID
  disagree, the flank's position is kept (the only one checked against the genome), and the rs ID's is named
  (position_source) and counted.

- Rainbow trout (G, 2026-11-12: add it as a second species, on the assembly of the AQUA-FAANG trout data, with the
  AQUA-FAANG data as the highlight and whatever public data of the salmon kinds exists; a species-specific release,
  and a species bar at the top right that picks the release). How it was done: Plan 7; what Claude chose on the way
  is under Provisional below and in docs/DECISIONS.md #38-#45.

- Your own tracks (G, 2026-11-15): a user's BED file (coordinates; the name as hover text; its own colours only when
  the file has them) is shown near the top of the Locus browser and offered as a Table filter, and is never scored:
  no tier, Overview or card changes. Global in a local install, private to the browser and expiring like results on
  a server. The limits (50 MB, 1,000,000 intervals) are in snpportal/AGENTS.md "Provisional".

- Rainbow trout chromosome Y is kept (G, 2026-11-14): scored, shown and in the ideogram (sdY and 3,928 AQUA-FAANG
  peaks are on it).

- New AQUA-FAANG salmon data (G, 2026-11-20): the gill ATAC-seq re-made in 2026 (gill states and peaks) and the
  ImmunoMap (head kidney after PBS, poly I:C or Vibrio) are Locus browser tracks ("integrated into the app now as new
  tracks to see") and are scored ("include gill and immunomap in the scoring"): the chromatin layer is the unified
  peaks v3, 27 conditions (gill: immature female and male, mature male; head kidney: three in vivo treatments), from
  release 2026-11-20. The ImmunoMap's new label Bivalent_or_mixed_active/polycomb counts as weak, like Bivalent; the
  disease_resistance preset is head kidney, gill and liver, and gill and head_kidney presets were added. The release
  was built and published by the `species-data` workflow (G chose it over his Mac; removed 2026-12-11, as releases
  are built on Orion). Claude's display choices:
  DECISIONS #48. Release 2026-11-20 was built from the unified peaks v3; salmobase has had v5 since 2026-11-23 (gill
  and head kidney states from retrained models, the same peaks), which the next release takes.
- NCBI RefSeq is the Locus browser's default gene lane (G, 2026-11-20), one isoform per gene (the most CDS bases);
  Ensembl genes (their gene pages and Ss4R duplicates) and every isoform of both are one click away. Thin lines
  separate the tissues, the ImmunoMap and the DevMap in the Chromatin states and Regulatory elements drop-downs (G,
  2026-11-20).
- Variant scores (I16; G, 2026-11-21): ChromBPNet first, one model per AQUA-FAANG condition trained on the ATAC-seq
  read alignments (bigWigs can't be used), in its own repository run on Orion, where the data are; DeepFARM retraining
  and a CADD-like score later. The starting brief, with the data, plan and hand-back format: docs/CHROMBPNET.md.
- The public pool (DECISIONS #15; G, 2026-11-21): the Overview's public background, the benchmark's controls, the panel
  designer's and chip comparison's public candidates and the gene pages' public variants all come from the 504-fish
  panel's common sites (public MAF >= the designer's design.min_maf, 0.05): 3,436,671 sites on all 29 chromosomes in
  release 2026-11-20, instead of the 1.6M sites of the 12 AQUA-FAANG fish's VCF (70 on chromosome 10). G chose the
  common sites over a sample of all 7.6M, which are half rare. snpscore.pool.SITES; the README's "Public background pool".
- Scoring first (G, 2026-11-21): after the data to visualise, the scoring of the SNPs is the most important thing. It
  will be customisable but needs a good starting point, either real basic or learned from other functional genomics
  projects (ENCODE, GTEx, GTEx for animals). The research and the options are docs/SCORING.md, its questions for G
  DECISIONS #49-#53, the order of work TRACKER "Next" (S0-S8). The weights stay G's: the research gives an order of
  evidence, not numbers. G, 2026-11-22: long research runs one thing at a time, the most important first, so that the
  usage allowance doesn't run out mid-way; no large multi-agent runs unless G asks.

- Structural variants (G, 2026-11-24): users can score structural variants (any list of regions: an SV VCF, BED, a
  table, or pasted chrom:start-end lines) instead of SNPs, "scored in the same way, except ignoring anything that would
  require a specific base position"; "any functional data that overlaps the SV region counts towards evidence of
  function impact"; the results stay as close to the SNPs' as they can; published SVs join the known loci, with an
  example set. Built as `snpscore sv` (sv.py) and the Score page's Structural variants tab; Claude's choices are under
  Provisional and in docs/DECISIONS.md #55-#57.
- More layers of evidence (G, 2026-11-24: "Add the pike layer, and do any testing to improve this data layer. Add a
  layer of scoring based on ATAC summit distance and signal strength. Add a plan for Missense effect score (run on
  orion?)"; the weights are settled after more data is gathered): `pike` and `summit` are release layers of both
  species and terms in weights.yaml with weight 0, shown and never counted until G sets them (DECISIONS #54, #58;
  what Claude chose in building them is under Provisional); the missense plan is docs/MISSENSE.md (DECISIONS #59).
  ChromBPNet allele effects are expected from the Orion repository at the end of that week.

- Users' own weights and score bands (G, 2026-11-27, in the design chat: a weight per kind of evidence and the three
  band cut-offs, "the default based on prior expectations from the public snps"). On 2026-11-28 G chose one way to set
  them, the Tier rules mixer (below; "Combine": its engine and extras, opened from the Score page's Evidence weights
  and the Table's Weights, with the Focus by condition and blank cut-offs added). Cut-offs left blank ('From the
  public SNPs') with rules of the user's are set from the public pool: "Keep the default bands' shares" (DECISIONS
  #77), the cut-offs under which its shares at or above each come closest (by ratio) to those the rules in use give
  (jobs.tier_cuts, jobs.cuts_from_public), so the rules in use keep their own cut-offs.
- Builds on Orion, releases on salmobase (G, 2026-11-24): releases are built on Orion from now on ("faster as we can
  run slurm jobs, have access to salmobase data there"), the built snapshots are uploaded to salmobase's data files,
  and the live app and installs retrieve them from there; the work continues in a chat on Orion over SSH. The brief,
  with what the next build contains and what has to be found out there: docs/ORION.md. Publishing (G, 2026-11-25:
  "We need only to make links and then rsync to salmobase server. Do a test and then if it passes upload the data"):
  `snpdata/prep/orion_publish.sh`; releases 2026-11-24 and trout-2026-11-24 are there since 2026-11-25, and serve.py
  DATA_URL and tools/get_data.sh read them from there.
  The same day G set the build's contents (docs/ORION.md has the list): the ChromBPNet scores wait for a later
  build; the AQUA-FAANG citation becomes the published paper; a snapshot holds "only data used in the portal or
  package tool" (no benchmark files); no pool with coding consequences, no fSalSal1 tables and no missense score
  yet; the place on salmobase is `datafiles/datasets/salmo-snp/`. Asked to choose where to start it, Claude chose
  Orion over `ssh orion` from G's Mac (attached to the cloud session), with the Mac giving only the inputs that are
  not online. G's rule for all Orion work (2026-11-20): never set a SLURM time limit.

- The build after those (G, 2026-11-25): "plan the next build using the new gill salmo-chrombpnet model available,
  and the new trout immunomap data on salmobase". Built on Orion and published the same day as releases 2026-11-25
  and trout-2026-11-25, which serve.py named until 2026-11-28 (docs/ORION.md "The build before" has the plan, the
  checks and the result). G's answers that day (DECISIONS #60-#64: "go with your recommendations for all five, except the full 9+
  million public snps. We'll do it, but just not at this point"):
  - Salmon gains the layer `chrombpnet_gill`, the gill ChromBPNet model's score per SNP (the absolute log2 fold
    change of predicted accessibility, each SNP by the fold that held its chromosome out), shown and not counted.
    Every public and Synchrosmolt site (9,288,186) is to be scored later, not now. Which smaller set comes first
    is Claude's choice (Provisional below).
  - "Can we make sure we have that useful track from chrombpnet to show effects": the Locus browser's score rows
    show the direction of each effect as the scorer's own browser track does (up and red: the alt allele predicted
    more accessible; down and blue: less). A score file may carry `effect` (signed) and `percentile` columns for it.
  - A user's own SNPs outside the scored set show 'not scored' in the Table. Their cards can run the model for
    one SNP at a time (Predictions on demand, below).
  - Trout head kidney (the ImmunoMap's PBS and Vibrio) counts in the tiers, as salmon's does: the trout release is
    built from the unified peaks v6 (19 conditions).
  - `Weak_accessible_chromatin` (the trout PBS model's ATAC-only state with weak emission) is a weak state, as
    Accessible_chromatin.
  - Vibrio's summits: from a MACS2 call on its four good fish's merged reads if that is quick to make with the
    AQUA-FAANG files, else the build goes without them.

- Predictions on demand (G, 2026-11-25: "we do have the gill model online. Can we add the feature to see the effect
  with a button in the snp card? on demand from the server?"): the SNP card's 'Predict with ChromBPNet Gill' button
  runs the gill model for that one SNP where the portal runs (the demo's server, or the user's computer) and shows
  what it predicts with each allele: the direction, the log2 fold change, its rank among the model's 100,000 random
  public SNPs and the two predicted profiles. Shown, never counted. It needs numpy and onnxruntime, an optional
  extra, installed on the demo, in the container, in CI and in cloud sessions; the model's files are fetched from
  salmobase when first needed and checked. The models are listed in snpportal/lib/models.yaml, apart from the data
  releases, so it works with any salmon release. How: snpportal/README.md "Predictions on demand". Also that day: a
  release builds without a score file that is not published yet ("It might not include chrombpnet scores").

- Faster and simpler builds, tests and deploys (G, 2026-11-25: "Yes if it's changed you can fetch again. Yes reuse
  where you can to save time between releases"; then "Look for ways for in the next releases to speed up and simply
  the building, testing and deploying. From now, the builds will run on orion in a separate orion ssh chat, using a
  build plan it pulls from the repo and serve the data by syncing it to salmobase. For now we deploy to NREC, but
  soon we'll move the app to the salmobase server. There we can use the same data that's deployed on salmobase").
  Built: `snpdata fetch` downloads a salmobase file again when the server's copy has changed; a build copies the
  layers that did not change from the release before, only from one built by the same code, and writes layers in a
  full row order, so the same input gives the same bytes; the plan and the steps of a build are the first section
  of docs/ORION.md, which the Orion chat pulls; `tools/check.sh` runs the suites side by side; `salmo-snp
  download` fetches only the files that changed. Proposed and not built, for G to choose (DECISIONS #67, #68; docs/ORION.md "Faster and simpler builds,
  tests and deploys"): who says which release is current, and how the build chat hands back.
- Who does what, and the salmobase server (G, 2026-11-25: "we should prepare to setup the deployment option to
  salmobase server. Then we can work on feature development in this chat, and then hand off building and deploying
  releases to salmobase in the orion ssh chat"). Feature development is the cloud chat's, by pull request; the chat
  on Orion builds the data releases, publishes them, and installs and updates the portal on the salmobase server,
  each when G says. Its briefs are docs/ORION.md and docs/SALMOBASE.md: keep them complete, as that chat has
  nothing else. Prepared, and tried on a mock of the server's folders (0.2.0 runs on the test server,
  test.salmobase.org, since 2026-12-11; salmobase.org not yet): with
  `SNPSCORE_SALMOBASE` naming the server's datafiles folder the portal reads the releases, the genomes, the
  AQUA-FAANG tracks and the models' files where they are published and writes nothing there; `deploy/server.sh`
  starts it in a container or from a virtual environment; `deploy/survey.sh` reads what the server offers;
  `tools/smoke.sh` tests a running portal, `prep/release_test.sh` built releases before they are published.
  Claude's choices, PROVISIONAL (DECISIONS #65): the portal shows the releases its version names, not a newer one
  in the folder; the server builds no pool (they come from Orion with the release). The NREC demo stayed until G
  retired it (2026-12-11, below).
  How salmobase itself runs (its repository, https://gitlab.com/elixir-nmbu/salmobase, public; G pointed to it,
  2026-11-25; docs/SALMOBASE.md has it): a Docker Compose project (app, db, docs) with Apache inside the `app`
  container, its configuration copied into the image, `/docs` sent to the docs container by name, and `/snp` free.
  So the portal is a container of its own in a compose project of its own (`deploy/compose.salmobase.yml`) on
  salmobase's network, named `snp`, and one block in salmobase's Apache file sends `/snp` to it: the one change in
  salmobase's repository, kept here as `deploy/salmobase-snp.patch` for a merge request there, which G accepts (G,
  2026-11-25: "I have access to the repo and can accept the pull"; a cloud session has no GitLab login, so the
  branch is pushed from a clone that has: G's, or Orion's). Being a second Django on one host name, its cookies have names of their own and the path
  `/snp/`. Tried with salmobase's real Apache file and a stand-in for its Django. The server itself cannot be
  reached from a cloud session: what is still unknown is a table in docs/SALMOBASE.md, filled in by the survey.
  Navigation between salmobase's pages and the portal is left for later (G, 2026-11-25: "Don't worry about
  navigation to and from salmobase for now"): the portal is an address.

- Your own tier rules (G, 2026-11-26: "the option to upload a custom weights yaml (with a link to download the latest
  one to modify), and also a large pop-up box in the middle of the screen that has all the scoring factors listed with
  sliders and a text box ... to adjust like a sound mixer. Then this custom weights will be in their browser to score
  the snps or change the scored results on the fly"): the Tier rules mixer on the Score page and on every finished
  result (snpportal/snpportal/rules.py, `_mixer.html`, portal.js): a fader and a number box per evidence term, the
  tier cut-offs and the chromatin states; upload a weights.yaml, download the standard one or these. A user's rules
  live in the browser (localStorage) and go with each new list; on a results page the mixer shows the tiers the faders
  would give and Apply tiers the job again (jobs.retier). Claude's choices: DECISIONS #69-#72 (Provisional below).
  Then (G, 2026-11-26): "Make the sliders horizontal, and grouped logically" (chromatin and regulatory elements,
  genes and proteins, conservation, allele effects, tier cut-offs); and "make it able to focus the type of elements,
  like choosing certain tissues extra or to just focus on elements from a give tissue, we need that option": the
  mixer's Focus (the tissues ticked are the job's presets.all; active and weak states count there, activity only
  elsewhere as 'Active, other tissues', active_elsewhere). This amends 'All conditions' (2026-10-11) for a user's own
  rules only: the standard rules, and so the portal's default tiers, still count every condition, and a focused
  result says its focus (its header, the Overview's 'Tier for your focus: ...', its downloads).
- ChromBPNet liver, and effects first (G, 2026-11-26: "We have now a chrombpnet model for liver online, add that to
  the prediction. Reduce the prediction test, and give the result for gill and liver when the button is pressed";
  then "The ChromBPNet needs to focus on effect too, make it obvious the size difference in the atac peak, not just
  p-value significance of it"): lib/models.yaml has the liver model (salmobase datafiles chrombpnet/AtlanticSalmon/
  v1/Liver/); the card's one Predict button runs every model of the assembly, a row each: the predicted ATAC signal
  with each allele as bars on one scale (replaced by the five fold models' dots and their mean's line under one axis,
  G 2026-11-30: "Replace the barplots with the dots and mean lines for the fold changes"; the notes in an (i) at the
  top, the profiles in a fold), the change in percent and log2, then the rank and how peak-like the place is; the
  text is shorter. Everywhere a ChromBPNet score shows, the size of the change comes first: the Table's
  Scores column and the card ('↓ 14% · top 1%'), and the Locus browser's ticks (dots since 2026-12-11, below), whose
  height is now the size of the change (|log2 fold change|, square-root scaled: browser.EFFECT_FULL), not the rank. Own rules can
  count a score layer from a least change as well as a rank (variant_scores {percentile, min_score}).
- Deployed as a Docker image (G, 2026-11-26: "soon, we'll only be deploying as a docker image. We should have the
  docker uploaded into the same salmobase datafiles, then salmobase can use this docker to set it up on it's server.
  That'll let users also be able to choose between a local docker installation, or the python package"): one image
  per version (snpportal/deploy/Dockerfile; deploy/image.sh build). Where it is published (G, 2026-12-11, below:
  GitHub, not salmobase's datafiles): the release workflow of each vX.Y.Z tag pushes it to GitHub's container
  registry as ghcr.io/garethgillard/salmo-snp:<version> and :latest. It also attaches it to the GitHub Release as one
  file, salmo-snp-<version>.docker.tar.gz with its sha256, beside compose.salmobase.yml and smoke.sh. salmobase's
  server pulls it, or loads the file when it cannot reach GitHub, and runs it with that compose file: no clone, no
  build (docs/SALMOBASE.md). The same image runs on a user's own computer: `salmo-snp-server local` downloads and
  checks the data into its volume at the first start and serves on the host's 127.0.0.1 only, keeping results until
  deleted, as the Python package does (README "Run it on your own computer"; snpportal/README.md "A Docker
  install").
- Usage documents wait for 1.0 (G, 2026-11-26: "don't update usage document yet, like the tour. Let's wait till a
  first official release to make the tour and help docs final for version 1.0"): no new tour screenshots or Help and
  README user-guide rewrites for each change until the first official release; a statement a change makes false
  (how long results are kept, say) is still corrected where it stands.

- The scoring decisions (G, 2026-11-26: the questionnaire, https://claude.ai/artifact/LuWBehDLFAb8yXQzdjEnQ3, and the
  scoring chat's hand-off; docs/DECISIONS.md has each row): active = Active_TSS and Active_enhancer at equal weight
  (3); weak (1) = primed enhancers and the flanking states, while poised, bivalent, accessible chromatin, the ImmunoMap's
  bivalent or mixed active/polycomb and the trout ImmunoMap's weak accessible chromatin count 0 (G: "I want the weak
  states set to 0", read as these and not primed and flanking; correct it if G says otherwise). Not counted either:
  repressed polycomb, quiescent, ZNF genes and repeats, Unknown_1 and Unknown_2. Synonymous 1, like a UTR, and the
  public pools carry coding consequences so that it applies to them as to uploads ("Add it": `snpscore pool` runs the
  sequence step whenever the genome is on the disk). Conservation is the highest of its evidence, not a sum ("pike
  aligned only is 1, but a CNE or a GERP alignment is 2"): `constrained` 2 = a GERP element or a pike CNE (the `cne`
  layer, both species; trout untested), once if both, and `pike` 1 only where neither (gaps closed up to 50 bp). The
  other weights (coding and splice 3; UTR, Ensembl regulatory where AQUA-FAANG has no peak, motif and active elsewhere
  1) and the tier cut-offs 5 / 3 / 1 stay; the presets stay (disease_resistance = HeadKidney + Gill + Liver, G
  2026-11-20; development = the 5 DevMap stages; one per tissue and `all`); molQTL 0; summit 0 until allelic imbalance
  and the ChromBPNet effects have tested it, then 1 for the rule; ChromBPNet and allelic imbalance 0 until each passes
  a test among SNPs inside peaks, then 1 point from a least change of |log2 FC| 0.2 ("If there's so few snps, we can
  lower to 0.2"; ChromBPNet and summit changed after their test: "ChromBPNet counted", 2026-12-08, below). Distance to the gene start stays a matching variable. SNPs with one tier and score: known locus,
  constrained, assay pass, MAF (results.tie_break). The eQTL benchmark is a check, not a calibration; v0.1 needs the
  lower 95% bound of tiers 1-2 at eQTL leads above 1 (`snpscore benchmark` prints the line; the release build stops on
  a fail); a one-tissue molQTL set is scored with that tissue's preset. The GWAS prior's slope is 0.3, the uniform
  prior shown beside it. The missense plan as written, and when it counts: damaging 3, other missense 2, synonymous 1.
  The mixer: a weight and a cut-off each up to 99 ("Cap the score at <100 is fine"), one decimal place, the user's
  cut-offs in view. The pool of release 2026-11-25 goes from tiers 1-4 0.38 / 6.16 / 8.49 / 84.98% to 1.09 / 5.75 /
  18.42 / 74.74% (423,043 SNPs up a tier, 36,729 down; before synonymous). The salmon-centred conservation alignment
  waits: G takes it up here, with no score until its layers exist.
- The latest data on salmobase (G, 2026-11-28: "Now we need to add in the latest data that is on salmobase"): serve.py
  names releases atlantic_salmon-Ssal_v3.1-2026-11-26 (until 2026-12-08: the 14 ChromBPNet models, below) and
  rainbow_trout-USDA_OmykA_1.1-2026-11-26 (built on Orion
  on 2026-11-26 with G's scoring rules: the `cne` layer, pools with coding consequences; docs/ORION.md "The build
  of 2026-11-26"), and lib/models.yaml the ChromBPNet brain, ovary and testis models (salmobase, 2026-11-27 and 28), so the
  card's Predict button runs five. None of the new models has a score file yet, so none is a release layer.
  `salmo-snp download` takes the pool published with a release when it fits the rules in use, and builds one with
  the genome only otherwise.
- The significance of a ChromBPNet effect (G, 2026-11-29: "We need some indication of the significance of the
  difference", then "write the brief, and make sure you do it correctly like was done in the paper"): empirical
  p-values against a dinucleotide-shuffled null, as Marderstein, Kundu et al. 2025 made them with variant-scorer
  (commit 0e1e341). Per fold model, 1,000,000 null variants from the benchmark's random public SNPs, and the right
  tail for |logFC| and JSD. The request to the ChromBPNet chat is docs/CHROMBPNET.md "Significance" (DECISIONS #80).
  Then (G, 2026-11-29: "go with your recommendations for 81 and 82"): the p-value of |logFC| is shown and P < 0.01 marked (#81); the card and the score layers use the
  mean of the five fold models, with the geometric mean of their p-values, and the benchmark keeps the held-out fold
  (#82). This amends the gill layer's held-out-fold scoring (2026-11-25) from its next scoring on.
- The first release, 0.1.0 (G, 2026-11-30: "set up for a first release version that has the chrombpnet predictions,
  but just for the tissues and immunomap, not the dev stages that we are waiting on. It'll also not have the p-values
  yet ... get a build at this stage ready to push to salmobase"): main of 2026-11-30 with the data releases of
  2026-11-26 as published (nothing to rebuild: their pools fit snpscore 0.1.0 and the rules), to be deployed on
  salmobase as the Docker image of the tag v0.1.0 (tagged 2026-11-30; it ran on the test server, test.salmobase.org,
  until 0.2.0 replaced it on 2026-12-11, below). The card's Predict button runs
  the models of brain, ovary, testis, liver, muscle and gill, and the ImmunoMap's head kidney after PBS, poly I:C and
  Vibrio once the ChromBPNet chat publishes their scorer files (listed now, 'not published yet' until then; no new
  version needed); not the DevMap stages; no p-values. The version stays 0.1.0 while the published pools are used: a
  pool records the snpscore version it was made with, so a new version makes every published pool stale until Orion
  builds new ones.
- Long lists, every ChromBPNet model, and precomputed effects (G, 2026-12-01). "go with option 1 and update the docs":
  a list longer than snpscore's `chunk_size(memory_limit)` (1M SNPs at the portal's 2 GB, 333,333 at 1 GB) is read
  whole, then annotated in parts of its input order and joined, so the 5M SNPs a list may have score within a job's
  memory (5M in 11 minutes and 2.1 GB at 2 GB; with 0.1.0, 4M ran out of it). "we have the full data from all
  conditions trained with chrombpnet, we also have all of the testing done to get the p-values. Can you make sure this
  is setup with the next pull to the site": lib/models.yaml lists all 14 models (the DevMap's five stages added; a
  model without `scorer/` says 'not published yet' until it is), an install reads a model's SHA256SUMS again once a day
  and fetches what changed (a republished manifest brings its null), and score files' `pvalue` and `jsd_pvalue` are
  read and the first shown beside the effect (#81). On salmobase that day: `scorer/` for the six tissue models only,
  and no null published (the five made, Brain, Ovary, Testis, Liver and Gill, being uploaded). "get chrombpnet to run
  testing for all known snps, so that we have precomputed results ... an estimate and ideally less than a week": the
  request to the ChromBPNet chat is docs/CHROMBPNET.md "Every model in the portal, and precomputed effects for every
  public SNP" (Claude's plan, for G to confirm once the chat has timed a pilot: the missing scorers and nulls, then the
  1.58M public SNPs in a peak of any model with all 14 models x 5 folds, about 664 GPU-hours, 4.6 days on six GPUs;
  the other 7.7M after, as G decides). The precomputed files become score layers of a later data release.
- The 14 ChromBPNet models in the portal (G, 2026-12-07, on the salmo-chrombpnet chat's hand-back of 2026-12-07 and
  Claude's plan: "All sounds good. Proceed as you recommend on all points. Aim to have a deployment on nrec complete.
  Build either in the cloud or on Orion for this"): every model's scores of the 1,581,477 public SNPs inside a
  training peak of any model (the mean of five, with its p-value; docs/CHROMBPNET.md) are one release layer,
  `chrombpnet` (format variant_score_set, the models side by side: as 14 layers a job took 10 s and 2.1 GB a million
  SNPs, as one 1.5 s and 1 GB; 216 MB in the release as decimals), shown, and counted since 2026-12-08 (below). The Table's Scores
  column names the strongest model among those with p < 0.01 and how many reach it ('↓ 40% Late somitogenesis · p
  0.00031 · 13 models p < 0.01'); the card lists all 14, p < 0.01 marked and the rest pale, ahead of the Predict
  button; the Locus browser has a combined row, the strongest model at each SNP by the Table's rule, and opened, a row
  per model in three groups (G, 2026-12-08: "Make a combined track, like with the other combined tracks ... then have
  the dropdown show all the model effects"), its dots pale where p >= 0.01 and hollow outside the model's own training peaks (the
  layer's `<key>_in_peak`). A combined layer is computed by the portal, not stored; the models' training peaks are
  not tracks (AQUA-FAANG's ATAC peaks are). The other 7.7 million SNPs show 'not scored' (Predict runs any SNP).
  The release is built on Orion (its Synchrosmolt input is only there): atlantic_salmon-Ssal_v3.1-2026-12-07,
  published on 2026-12-07 and named in serve.py since 2026-12-08 (since 2026-11-26 only `chrombpnet` added and
  `chrombpnet_gill` removed; docs/ORION.md "The latest build"). DECISIONS #83-#86.
- ChromBPNet counted (G, 2026-12-08, on the test among SNPs inside peaks, docs/SCORING.md section 6: "Don't worry
  about the previous rules, Go with 0.5 or whatever you recommend makes the most sense given our results now from
  testing, merge it and deploy to NREC"): Claude's recommendation, 1 point when any of the 14 models predicts a change
  of |log2 FC| 0.5 or more (the release's mean of five), once however many models do, whatever the rank or p-value
  (weights.yaml `chrombpnet: 1`, `variant_scores: {chrombpnet: {min_score: 0.5}}`; the rule for a set of models is
  snpscore's, `score.scored`: `tier_evidence` 'chrombpnet late_somitogenesis 0.74 (3 of 14 models)'). The test: no
  support at eQTL leads; caQTL leads 3.4 to 3.9 times their controls from 0.5 and the direction agreeing from 0.2; not
  passed at 0.2. The pool: 3,769 SNPs (0.11%), 2,250 up a tier. Only SNPs the layer scored can have it (a SNP without
  alleles at a scored site takes the site's values; an SV never has it, so a 1-bp SV now differs from a SNP there by
  this term); what Predict shows for any SNP is never counted. summit stays 0 until allelic imbalance tests it (#58).
  The mixer has a fader for the set ('ChromBPNet, any model') and one per model (each 0 in the standard rules), with
  the least change and rank of each. DECISIONS #53, #58. The same day G asked for the documentation "to be complete
  with the chrombpnet data and scoring. Add something about it to the tour as well so it's clear it's there to use":
  an exception to "Usage documents wait for 1.0" for ChromBPNet (README files, Help's Data and How scores are made
  and Why these weights, and a tour slide, 'Predicted allele effects'). Then "Can we make sure there is a column for
  this in the table that we can filter on": the Table's ChromBPNet column (the Scores column, until then off by
  default) shows by default after Chromatin, sorts by the change it shows, and filters by model, a least change
  (|log2 FC| 0.2, 0.5 or 1, or scored at all), p < 0.01 and direction, all met by one model; a filter only, like the
  Chromatin filter: the tiers keep the rule above.
- fSalSal1 as one update (G, 2026-12-10). Asked how far fSalSal1 was as an assembly to score SNPs against
  (converting its positions to a Ssal_v3.1 release needed only the alignment), G answered: "The only update worth
  doing would be to have a version with all data realigned and analysis to fSalSal1. Aqua-faang data is already
  available for V4 genome on salmobase. So we just need the other layers, like chrombpnet. I think this should be one
  big update though." So no fSalSal1 conversion on its own. Instead, ROADMAP I20 as one update: a salmo-snp version
  whose salmon release is built on fSalSal1 (NCBI GCF_965601325.2, its RefSeq annotation RS_2026_09), each layer
  made there. The release, the retrained ChromBPNet models, the code and the docs come together. AQUA-FAANG's
  re-analysis is on salmobase (datasets/Aqua-Faang/alt_genomes/fSalSal1/, November 2026: peaks, states, blacklist,
  signal and RNA-seq). The plan, layer by layer, with who does what: docs/FSALSAL1.md; its questions for G:
  DECISIONS #87-#93. Held for the next big release (G, 2026-12-11: "We'll hold on the new genome version for the
  next big release"): 0.2.0 stays on Ssal_v3.1.
- ChromBPNet base contributions in the Locus browser (G, 2026-12-11: "the latest chrombpnet contribution tracks are
  ready for all models ... I want all of this latest data integrated"; "Make how it's drawn similar to the other
  tasks, some easy to understand combined one, and expandable model specific tracks"; on the prototypes: "go with two
  tracks, but keep the lolipop points over the barplot like plotting for the predicted allele effects"): each model's
  contribution bigWig (DeepSHAP of the counts head, published in its release's tracks/, lib/models.yaml
  `contributions`) is read live, as the AQUA-FAANG signal, into a group of its own under the predicted allele effects,
  'Base contributions: ChromBPNet': a combined row stacking the tissues (each the mean of its models), and opened, a
  row per model in its tissue's colour; the area is each bin's highest and lowest contribution, smoothed over 10 bp,
  and from 300 bp the reference bases are letters as tall as their contribution. A model has values only around its
  training peaks: there its no-change line takes the row's colour, elsewhere it stays grey (G asked for no colour
  where nothing can be measured). The effects are lollipops (a dot on a stem, |log2 FC| 2 at full height, 0.5 at
  half; dashed lines at the change the tier rules count; the alt allele's letter beside the dot from 300 bp). Shown,
  never counted. Loaded after the page, so that it never slows the rest.
- The NREC demo retired (G, 2026-12-11: "don't need the nrec server anymore, as we'll be deploying the docker image
  to salmobase (handled elsewhere)"): nothing is deployed to the VM any more. Removed with it: the `deploy` and
  `species-data` workflows, the VM's scripts (snpportal/deploy/nrec.sh, update.sh, species.sh, github_deploy.sh),
  snpdata/prep/github_release.sh, release_from_demo.sh and remote_sites.py, and their tests. A version goes live as
  the Docker image of its vX.Y.Z tag, which the chat on Orion installs on salmobase (docs/SALMOBASE.md); data
  releases and their pools are built and published on Orion (docs/ORION.md). Left for G: the VM itself, the
  repository's NREC_DEPLOY_KEY secret, NREC_HOST variable and the VM's read-only deploy key.
- salmo-snp 0.2.0 (G, 2026-12-11: "Yes make it version 0.2.0", after the contribution tracks and the NREC removal).
  It is the code of main with the data releases serve.py has named since 2026-12-08 (no new data release): the
  ChromBPNet base contributions, the counted ChromBPNet effects, and no NREC demo.
  - Its image is GitHub's (G chose "GitHub + ghcr.io" over a copy in salmobase's datafiles: DECISIONS #94). The
    release workflow pushes ghcr.io/garethgillard/salmo-snp:<version> and :latest, and attaches the image file,
    compose.salmobase.yml and smoke.sh to the GitHub Release; deploy/publish_image.sh is gone. The package on
    ghcr.io was public from its first push (an anonymous pull works, 2026-12-11).
  - Released on 2026-12-11: G pushed the tag v0.2.0, and the release workflow made the GitHub Release (the wheels,
    the image file, compose.salmobase.yml, smoke.sh) and the image on ghcr.io. The same day the chat on Orion rebuilt
    both pools with 0.2.0 and published them (docs/ORION.md "salmo-snp 0.2.0 on salmobase"). They fit 0.2.0.
    Salmon's tiers are 34,373 / 172,721 / 662,222 / 2,567,355 sites, as a cloud session's build gave; trout's are
    unchanged.
  - Live on salmobase's test server, https://test.salmobase.org/snp/, since the evening of 2026-12-11 (G: "Done.
    Latest release is live"; "We're now done on version 0.2.0"): health ok, release 2026-12-07, the pool fits, 14
    models. Its datafiles folder is a copy of its own, so release 2026-12-07 and both pools went there first (0.2.0
    does not start without its release; docs/SALMOBASE.md "Where it stands"). salmobase.org gets the portal and the
    Apache block when G says.
  - Its documents (G: "The documentation, in the repo and in the help, should be up to date on everything for
    version 0.2.0, including a simple way to install and run locally either through python or through the docker
    image (docker or singularity, whichever is most common to describe)"). The README and Help's Run it locally say
    how to install the version with Python or with Docker. Claude chose Docker: it is the more common of the two on
    the computers the portal is for. Also, the image's local mode stays on 127.0.0.1 through Docker's port mapping,
    which Singularity (Apptainer) does not give, as its containers share the host's network. On a cluster without
    Docker, the documents point to the Python install. This is an exception to "Usage documents wait for 1.0" for
    the install pages and for statements that 0.2.0 makes false. The tour stays as it was retaken for 0.1.0 and
    for ChromBPNet.
- The local install's steps (G, 2026-12-12). G tried the README's Python install on a Mac: `python3 -m venv` took the
  conda base's Python 3.9.1, and pip refused salmo-snp ("requires a different Python: 3.9.1 not in '>=3.11'"). G
  asked: "update the README and Help page too, make it foolproof and less commands and code as possible for people
  to set it up locally". Claude first made uv the installer; G then asked: "Is uv typical? I've never heard of it. I
  don't want to scare people of something new that's unrelated to the app". So the steps use the tools the portal's
  users know. Claude's choices, which G confirmed (2026-12-12: "sounds good this way, you can merge"; DECISIONS #96):
  - Step 1, the same three lines in conda (conda-forge) or a venv: an environment made with Python 3.12 by name
    (`python=3.12`, `python3.12 -m venv`, `py -3.12 -m venv`), so whatever `python3` is can't be taken; then `pip
    install "salmo-snp[chrombpnet] @ https://github.com/garethgillard/salmo-snp/archive/v<version>.zip"`. Without
    conda, Python 3.12 comes from python.org (macOS, Windows) or the system's packages (Linux). Step 2: `salmo-snp
    download`, then `salmo-snp serve`.
  - The address is the tag's source zip: it needs no git, and pip builds it in seconds. The predictions extra is in
    by default; on an older Linux or macOS without onnxruntime's wheels, `[chrombpnet]` is dropped. uv is one line
    for those who already use it (README "More on the Python install"; its Python on macOS reads the system's
    certificates).
  - HTTPS (bbi.https_context: the downloads, the locus browser's tracks, the models' files): a Python without CA
    certificates of its own, as python.org's on macOS until its 'Install Certificates' step, trusts the system's
    bundle, /etc/ssl/cert.pem. Before, its downloads from salmobase failed.
  - `salmo-snp serve` downloads this version's release, genome and pool when they are not here, as the Docker image's
    first start does (serve.fetch; without a network it uses a release here). That is new code, not in 0.2.0, so the
    documents keep `salmo-snp download` until a later version is released; then step 2 can be `salmo-snp serve`
    alone, and an update needs no download either.
  - tools/user_install_test.sh runs these steps in CI (a venv, pip, from the wheels it builds).

Provisional (chosen by Claude on 2026-10-06 so the prototype works; G to confirm or replace, then move to Decided):
- Benchmark controls matched on distance to the nearest gene and public MAF (0.05 bins), not LD.
- Known loci set includes GWAS lead SNPs (six6, bco1l), not only likely-causal missense SNPs (vgll3).
- Portal roadmap v2, stage 1 (2026-10-06):
  - Known-locus window 50 kb; effect alleles vgll3 Met54Thr T / Asn323Lys C = early maturation; bco1l direction 'to verify' (strand).
  - Upload QC: assembly warning when (mismatch + strand_flip) / checked > 10%; remote genome checks a 200-SNP sample;
    duplicates = same chrom, pos, ref, alt (first kept); only chromosomes 1-29 are accepted (scaffolds rejected).
  - Locus browser default tracks (tracks.yaml defaults): ATAC, replicate R1, at most 8 rows; preset `all` = first condition
    per tissue incl. Gill and one embryo stage.
  - Palette: tier 2 #2171B5 (AA contrast), ChromHMM colours in one dict (palette.STATES) until G picks AQUA-FAANG itemRgb.
  - Portal limits: 5M SNPs (G, 2026-11-27, from users), 300 MB upload, a Design panel of 150,000 SNPs, 10,000 pasted
    lines; results kept 30 days on a server (G, 2026-11-26: "for now, for a month"; 24 h before), until deleted on a
    local install (G, 2026-11-03); privacy statement and citation text need G.
- Portal roadmap v2, stages 2-3 (all in weights.yaml blocks, labelled PROVISIONAL in the UI):
  - Assay QC `assay`: 35 bp flanks, GC 0.30-0.70, repeat share <= 0.5, homopolymer <= 6, no public variant in the flanks (warn);
    LORe/blacklist/A/T-C/G warn; fail on ref mismatch, non-SNP or N. Only ~15% of public SNPs pass (salmon is ~60% repeat): revisit.
  - Panel designer `design`: 384 markers, half backbone (best SNP per genome bin), 20 kb min spacing, MAF >= 0.05, <= 2 per gene,
    <= 1 per AQUA-FAANG element, blacklist excluded; chip comparison window 10 kb, chip gaps > 1 Mb.
  - Fine-mapping `finemap`: Wakefield ABF, prior SD 0.2 (W 0.04), functional prior exp(0.5 x tier_score), 95% credible sets,
    5e-8 / 1e-5, 1 Mb clumping; one causal variant per locus and no LD reference (stated on the page).
  - Locus browser: up to 8 signal rows (R1), ATAC/H3K27ac/H3K4me3, signal and ChromHMM up to 500 kb, lanes up to 2 Mb, 4 s deadline.
  - Vendor layouts (Illumina 60 bp TOP/BOT, Axiom 35 bp, KASP 50 bp) are 'to confirm against the vendor template' (see docs/RESEARCH.md 5).
- Push 3 (2026-11-04, DECISIONS #30-#33, #35, #37): panel purposes, mixes and target sizes (weights.yaml design.presets,
  target_sizes); the chip upgrade's QC (call rate 0.95, HWE p 1e-6); probe uniqueness shown, never flagged
  (assay.max_paralog_identity: null); variant scores shown, never counted (variant_scores: {}); the data-handling
  sheet's wording; Primer3 (70-120 bp products,
  150 bp flanks) and Agena (100 bp flanks, layout unverified) files; ICSASG_v2 converted only inside blocks of EVA rs
  IDs with one offset (layers.yaml liftover); fSalSal1 from same-chromosome minimap2 asm5 alignments, mapq >= 5,
  overlapping blocks dropped (DECISIONS #37; the alignment postponed, G 2026-11-06: no fSalSal1
  tables in a release until I20).
- The gill ChromBPNet scores' first set (2026-11-25, DECISIONS #60; superseded on 2026-12-07 by the 14 models' layer,
  above): until every site is scored, the public and
  Synchrosmolt SNPs inside the model's own training peaks (216,592 SNPs in the gill MACS2 peaks; 216,586 scored in
  release 2026-11-25, on CPU in about an hour), where its predictions mean the most. The layer's percentile is the scorer's, among 100,000 random public
  SNPs, so 'top 1%' reads the same whichever set is scored.
- The pike and summit layers (2026-11-24, DECISIONS #54, #58; docs/SCORING.md section 6 has the tests):
  - `pike`: the bases with alignment depth to northern pike in AQUA-FAANG's salmon-trout-pike alignment, alignment
    gaps of up to 50 bp closed (layers.yaml `max_gap`; chosen from the eQTL test: SNPs in gaps of up to 50 bp are
    lead SNPs as often as aligned ones, in longer gaps not). Trout: the same rule, untested there.
  - `summit`: the summits of each condition's nf-core MACS2 peaks (merged replicates) that lie inside a robust peak;
    summits within 25 bp of each other count as one, with the values of the highest-ranked (`window`); none is
    reported beyond 500 bp (`max_distance`); strength is the rank among the condition's own peaks, because fold
    enrichment differs between conditions (median 3.1 to 6.5).
  - The summit rule (weights.yaml `summit`): within 50 bp of a summit in the strongest quarter of its condition.
    Weights: pike 1 and summit 0 (Decided, 2026-11-26).
- The `cne` layer (2026-11-26, DECISIONS #74): where two CNEs reach one base (two pike rows in an alignment block, or
  a trout block in two files) the older clade keeps it; neighbouring runs of one CNE in two alignment blocks are not
  joined, so the counts compare with the scoring chat's (salmon: 1,438,398 runs, 33,649,069 bp, 403,884 CNEs).
- Rainbow trout release (2026-11-12, DECISIONS #38-#45; the tier rules are salmon's weights.yaml, unchanged):
  - Layers: AQUA-FAANG unified peaks and ChromHMM states (17 conditions: brain, liver, muscle by maturity and sex, five
    embryo stages; no gonad states; from the release after trout-2026-11-24 also the ImmunoMap's head kidney after
    PBS and Vibrio, 19 conditions: Decided, 2026-11-25), blacklist, LORe regions, Ss4R duplicates (the same salmon-trout table, its Omyk
    rows) and synteny; Ensembl 116 genes, regulatory build and GERP; NCBI RefSeq models; JASPAR motifs (G's salmon
    rule); EVA release 9 rs IDs (USDA_OmykA_1.1, and Omyk_1.0 as the older assembly). No molQTL, expression, Bgee,
    genetic map or position conversion (EVA has too few rs IDs on Omyk_1.0 for blocks).
  - Public allele frequencies: the only public genome-wide set found on USDA_OmykA_1.1, the University of Maryland
    low-pass study (ENA PRJEB109732: 462 farmed fish at about 1x, imputed by Gencove, genotypes with posterior >= 0.9).
    Counted from the genotypes of its three cohorts (all 462 fish), biallelic SNPs on chromosomes with MAF
    >= 0.01 and a genotype in at least half of the fish. ENA open data; frequencies only.
  - Unplaced scaffolds are not kept, as for salmon (chromosome Y is: Decided).
  - Known loci (G asked for a catalogue from the publications, 2026-11-13; `rainbow_trout/catalog/known_loci.tsv`, 11
    rows, to vet: #38): gene regions where the published markers are not placed on USDA_OmykA_1.1 (greb1l and rock1,
    migration timing; six6, age at maturity; sdY) and QTL windows published on this assembly (BCWD resistance, 3; IHNV
    resistance, 4: those with a false-positive probability under 0.1). No SNP rows and no effect alleles yet, so
    uploads get a badge only near the four gene-region rows. The Locus browser opens at greb1l and rock1.
  - The public pool: since 2026-11-21 the salmon rule (Decided), so an even sample of at most 4,000,000 (MAX_SITES) of
    the public sites with MAF >= 0.05: 3.37M of 13.5M (before: 2,000,000 of all 18.8M).
- The tier rules in use (2026-11-26, TRACKER S7: G asked for the audit's gaps to be fixed first): the shipped
  weights.yaml, or an own copy that SNPSCORE_WEIGHTS names (`salmo-snp` sets it to the data folder's weights.yaml,
  which `salmo-snp rules --copy` makes and a package update leaves alone; snpscore's commands also take
  `--weights`). A file with a mistake is refused, each one named by its key (snpscore.check_weights; the portal's
  design and priors blocks in lib/export.check_rules): the portal does not start (system check E004) and makes no
  job. Results compare only with a public pool scored with their own rules (jobs.pool_file; otherwise the Overview
  says why it leaves the background out). A Design panel takes the rules of its first source and refuses a list
  scored with others; saved versions keep them and download with their stored tiers. Outputs name the rules
  (validation.json `rules`, Parquet key-value metadata, the pool's stamp, the benchmark's head, gwas.json).
- A user's own tier rules (2026-11-26, DECISIONS #69-#71; the bounds and decimals G's, 2026-11-26): only the scoring
  blocks (weights, tiers, the state lists, summit, variant_scores) are theirs, the other blocks stay the portal's; a
  weight and a cut-off each at most 99 with one decimal place, a file at most 100 KB without YAML anchors; faders 0-10
  and 1-20 in steps of 0.5 (rules.py). Kept in the browser only; a job
  keeps the rules it was scored with, and Apply re-tiers it through the job queue. Results with own rules compare
  with the public pool tiered again with their rules (jobs.own_background, cached in the results folder).
- Structural variants (2026-11-24, DECISIONS #55-#57): each evidence term counts once however many elements an SV
  overlaps (a 1-bp SV scores as a SNP at that base); per condition the strongest state of the peaks it overlaps; the
  most severe gene region; Ensembl regulatory only without an AQUA-FAANG peak; insertions and breakends are their
  junction's two bases; inversions and translocations count over their whole span. SV jobs have no panels, vendor
  files, priors or public-SNP comparison. Catalogue rows of `type` sv (`start`, `end` 1-based, `svtype`): salmon 6
  (Stenløkk 2022 chr18 and chr9 inversions, `local_adaptation`; Bertolotti 2020 farmed-vs-wild outliers,
  `domestication`), trout 2 (Omy05, `anadromy`; Omy17, `fillet_yield`). Examples: Known SVs, and 300 SYNTHETIC SVs
  that build makes (layers.yaml `demo_svs`).
- Coding consequences, molQTL benchmark, priors (2026-10-07): stop_retained counts as synonymous (synonymous 1: Decided,
  2026-11-26); splice donor/acceptor keep the splice weight; molQTL benchmark positives = leads with BF < 0.1;
  priors category order tier1_2, active, coding, constrained, regulatory (weights.yaml `priors`).
- Ss4R duplicates (2026-10-07): `ss4r` layer from the AQUA-FAANG SalmonTroutOrthologs.tsv on salmobase: the other
  salmon genes of a gene's clade on the paired chromosome of its syntenic quartet (any other chromosome when the quartet
  is unknown); class AORe/LORe from the clade or its neighbours; Ens106 gene ids used as Ens116 ids.
- Locus browser redesign (2026-10-08): no trait on the browser; signal tracks are the mean over a condition's replicates;
  combined tracks stack the tissue means; RNA-seq per-condition rows on a shared log scale.

Open (ask G; all collected with options and recommendations in docs/DECISIONS.md):
- Everything under Provisional.
- nf-rasqual tables: found public at github.com/datngu/nf-RASQUAL_paper (lead SNP per feature only; no licence on the repo;
  redistribution agreed, G 2026-11-10): which significance rule (paper: eigenMT BF < 0.1), which allele does pi refer to? (The alt allele's
  share, by the ChromBPNet direction test at caQTL leads, 2026-12-08.)
- Public AF: the 504-fish panel is mostly Bertolotti 2020 (PRJEB38061) wild/farmed fish plus the 12 AQUA-FAANG fish (hosting
  derived AF agreed, G 2026-11-10): how should the population be described? (docs/RESEARCH.md section 4)
- Enhancer-CNE source; vetting of the 40-row known-loci catalogue (docs/RESEARCH.md section 2).
- Data gap: the public 12-fish VCF (demo list, synthetic GWAS) has only 70 sites on chr10 and stops near 105 Mb on chr1,
  while the 504-fish panel covers both; should the demos use the 504-fish sites too? (The pool does: Decided.)
- Assay QC: flank repeat shares are mostly 0 or 1, so ~55% of public SNPs warn on 'repeat' whatever the cut-off; should fully
  soft-masked flanks warn at all? (without it ~46% pass instead of ~20%)
- Chip placement by flank (DECISIONS #34, #36): decided for now (see Decided); revisit with the first real ICSASG_v2
  manifest's counts: zero mismatches or some, and which position wins where the flank and the rs ID disagree.
- Not biology, still G's: the PyPI names, the systems the install is promised on, the Axiom assumption, what
  'genome comparison' means and the data-handling sheet's wording (DECISIONS.md #25-#30).

## Development
Tests use the small fixture in `snpdata/tests/fixture`, so they need no downloads.

```bash
conda env create -f environment.yml && conda activate salmo-snp   # conda-forge only; installs the three folders editable
bash tools/check.sh                                    # what CI runs: pyflakes, then the four suites side by side (~2 min)
(cd snpscore && python -m pytest -q)                   # or one suite at a time
(cd snpdata && python -m pytest -q)
(cd snpportal && python -m pytest -q tests && SNPPORTAL_WORKERS=0 python manage.py test snpportal --parallel)
salmo-snp serve                                        # the portal on http://127.0.0.1:8000/snp/, with the data below
salmo-snp serve --release snpdata/release/dev          # or a release you built
```
Rainbow trout (not needed for the tests: `snpdata/tests/fixture/rainbow_trout` is its fixture; `python
prep/make_fixture_trout.py` in snpdata/ re-cuts it):
```bash
cd snpdata && snpdata fetch --layers rainbow_trout/layers.yaml --data data/rainbow_trout/raw   # ~80 GB streamed, 2 GB kept
snpdata build --layers rainbow_trout/layers.yaml --data data/rainbow_trout/raw --out release/trout-2026-11-13   # ~1.5 h (motifs)
bash tools/get_data.sh rainbow_trout-USDA_OmykA_1.1-2026-11-26   # the published release (salmobase); a build: salmo-snp serve --release
```
Without conda: a Python 3.12 venv and `pip install -e "snpscore[test]" -e snpdata -e snpportal`, as CI. `bash tools/user_install_test.sh [python]` checks a new user's install (the wheels
installed with pip in a venv, as the README says, the newest dependencies allowed, publish -> download -> serve ->
annotate); run it after changing packaging, dependencies or serve.py.

The data for real use (not needed for the tests): `bash tools/get_data.sh` (`salmo-snp download`: the release
serve.py RELEASE names and its genome, from salmobase), checked and copied into the salmo-snp data folder (`salmo-snp
info` says where); then `salmo-snp serve`. A new release is built and published on Orion (docs/ORION.md:
`prep/orion_build.sbatch`, then `prep/orion_publish.sh`).

## Cloud sessions (Claude Code on the web)
- Setup: `.claude/settings.json` runs `tools/cloud_setup.sh` at session start (only when CLAUDE_CODE_REMOTE=true): it
  makes `.venv` with CI's Python (3.12) and the three folders editable, with the newest versions they allow, and puts
  it on PATH. The commands above then work as written, and `bash tools/check.sh` tests what CI tests; the tests need
  no network and no data. A new user's install on other Pythons: `bash tools/user_install_test.sh python3.13` (uv
  fetches others: `uv python install 3.11`, then `$(uv python find 3.11)`). Local auto-memory doesn't reach the cloud: these
  AGENTS.md files are the memory, so record decisions and how-tos here.
- The container is reclaimed when the session ends: push before stopping. `tools/get_data.sh` (a minute or two)
  puts the release and the genome in ~/.local/share/salmo-snp, from salmobase; rerun it in each new session that
  needs them.
- Network: the default (Trusted) allows GitHub and PyPI, so the tests work. `tools/get_data.sh` (the data), the
  locus browser's AQUA-FAANG tracks and the genome URL need `salmobase.org`; rebuilding
  the data (`snpdata fetch`) needs salmobase.org, ftp.ensembl.org, jun2026.archive.ensembl.org, ftp.ebi.ac.uk,
  ftp.sra.ebi.ac.uk, ftp.ncbi.nlm.nih.gov, jaspar.elixir.no, www.bgee.org and www.biorxiv.org: in the environment's
  settings (the cloud environment menu in the session's title bar, then Edit), Network access, add them under Allowed
  domains (the Limited level; Custom in older apps) with Allow package managers left ticked, or choose a broader level
  (https://code.claude.com/docs/en/cloud-environments#network-access). This environment reached all of them on
  2026-11-04, so check before changing anything.
- GitHub: the cloud proxy refuses GitHub's GraphQL API, so `gh` works only through `gh api` (REST): no
  `gh release download` or `gh pr create`. Pull requests, their checks and comments go through the GitHub MCP tools.
- EBI's FTP hosts (ftp.ebi.ac.uk, ftp.sra.ebi.ac.uk) reset about half of the connections through the session's proxy
  and serve about 1.5 MB/s per connection (2026-11-12): `snpdata fetch` asks again from where a download stopped
  (build.Resuming), but the trout cohort VCFs (7, 16 and 55 GB) took parallel ranged downloads here, processed in
  parts that are kept when done: a session's background processes die when its worker restarts or the session is
  paused, so make long steps resumable, run them with `setsid nohup`, and push often.
- Building and showing a feature (G, 2026-11-04: G sees changes before they are merged):
  1. Work on the session's branch, one feature at a time, with a test in the right suite (pytest for snpscore,
     snpdata and snpportal/lib; `snpportal/snpportal/tests*.py` for pages); `bash tools/check.sh` before each push.
  2. Try it on the real data: `bash tools/get_data.sh` once per session, then
     `DJANGO_ALLOWED_HOSTS='*' salmo-snp serve &` (still 127.0.0.1 only; the host list lets the Claude app's preview
     pane reach it) and report port 8000 to the app, so G can open the pages from the chat.
  3. Show it: `(cd snpportal && python manage.py screenshots /snp/... --out <scratchpad>/shots)` takes full-page PNGs
     of any pages (and says whether htmx and Bootstrap loaded); send them to the chat, before and after when a page
     changes. Score an example first when the page needs a job (`/snp/` POST `example=known_loci`, as
     tour_images does).
  4. Push and open (or update) the pull request; CI runs.
- A ChromBPNet model's scorer runs in a cloud session (2026-11-25, for the fixture's gill scores): a scratch venv
  with numpy and onnxruntime (not project dependencies), the model's `scorer/` files and
  `training_peaks.narrowPeak.gz` from salmobase laid out as in its release, and an uncompressed FASTA of the
  chromosomes needed, cut from the bgzipped genome (`zcat` and a filter on the record names; the scorer accepts a
  subset). Run one chromosome per process: 0.3 to 0.5 s a SNP on 4 cores, about 1 GB. Its scores of the model's
  test SNPs matched the published ones to 0.00001. The portal's own predictor (snpportal/lib/predict.py, the card's
  Predict button) is checked the same way: `SNPPORTAL_MODEL_TEST=<a folder for the model's files>
  SNPPORTAL_MODEL_GENOME=<the Ssal_v3.1 fa.gz> python -m pytest -q tests/test_predict.py` in snpportal/ (it fetches
  what the folder lacks). cloud_setup.sh installs numpy and onnxruntime, so the button works in a session's portal.
- Checking pages without a browser: fetch them with curl from a `salmo-snp serve` in the background;
  `bash tools/user_install_test.sh` checks the whole user path.
- Merging (G, 2026-11-04): features collect on the session's branch and its pull request, and go live only when G
  says so in the chat, usually several at a time (no auto-merge). Claude then merges the PR with the GitHub tools,
  once CI is green; the merge deploys nothing. Before merging, say whether the PR touches the CODEOWNERS
  files (the biology) and wait for G's OK. main's protection asks for a PR and the `tests` check, not approvals (the
  PRs are under G's account, and GitHub doesn't let an author approve). After a merge, the branch restarts from main
  for the next PR.
- Going live (G, 2026-12-11; the NREC demo retired): a salmo-snp version goes live as its Docker image. When G
  asks for a version, a pull request sets it in the four pyproject.toml files (with serve.py naming the data
  releases it expects); once it is merged, G pushes the tag vX.Y.Z (a cloud session cannot push tags), and the
  release workflow builds the wheels and the image as a GitHub Release and pushes the image to
  ghcr.io/garethgillard/salmo-snp; it is then installed on salmobase from Orion, which reaches salmobase's servers
  (docs/SALMOBASE.md; G, 2026-12-11), and `tools/smoke.sh` tests it there. A new data release: built and published on
  Orion (docs/ORION.md), named in serve.py RELEASE or RELEASES, merged, then in the next version. A stale public
  pool (after a change to weights.yaml or snpscore) is rebuilt and published beside its release by the chat on
  Orion (docs/ORION.md "A pool after a change to the rules"); until then installs build their own.
