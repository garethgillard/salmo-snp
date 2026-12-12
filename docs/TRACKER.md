# salmo-snp: tracker

What's next for the whole repository (snpdata/, snpscore/ and snpportal/). **Next** is the order of work; the
sections after it record what was built (ticked when built and tested), and their open boxes are the backlog.
Specs: [ROADMAP.md](ROADMAP.md). Questions only G can answer: [DECISIONS.md](DECISIONS.md) (ask, don't decide).
Background and reasoning: the plan doc "Functional SNP portal plan for salmon breeding".

## Where things stand (2026-12-12)
- **2026-12-12: the local install's steps, foolproof** (G, after the README's Python install failed on a Mac, where
  the venv took the conda base's Python 3.9.1: "make it foolproof and less commands and code as possible"; then, on
  uv: "I don't want to scare people of something new that's unrelated to the app"; DECISIONS #96):
  - the README and Help's Run it locally: an environment with Python 3.12 by name, with conda (conda-forge) or a venv
    (Python from python.org or the system), then `pip install "salmo-snp[chrombpnet] @ <the tag's zip>"`; then
    `salmo-snp download` and `salmo-snp serve`. uv is one line, for those who already use it;
  - a Python without CA certificates of its own (python.org's on macOS) trusts the system's (bbi.https_context);
  - `salmo-snp serve` downloads the data it lacks before it starts (serve.fetch), from the version after 0.2.0;
  - tools/user_install_test.sh runs the steps with pip in a venv (Linux with Python 3.11 and 3.14 on every pull
    request, macOS and Windows in platforms.yml).
  G confirmed the steps and the pull request (#66) was merged the same day ("sounds good this way, you can
  merge"). Next, when G says: a version after 0.2.0; then step 2 is `salmo-snp serve` alone.
- **2026-12-11: salmo-snp 0.2.0 released and live on the test server; 0.2.0 is done** (G: "We're now done on
  version 0.2.0").
  - G pushed the tag v0.2.0. The release workflow made the GitHub Release (the wheels, the image file,
    compose.salmobase.yml, smoke.sh) and pushed the image to ghcr.io, public from the start.
  - The Orion chat rebuilt both public pools with 0.2.0 and published them. Both fit 0.2.0; salmon's tiers are
    34,373 / 172,721 / 662,222 / 2,567,355 sites, and trout's are unchanged.
  - That evening 0.2.0 replaced 0.1.0 on https://test.salmobase.org/snp/ (G: "Done. Latest release is live"). The
    test server's datafiles folder is its own copy, so release 2026-12-07 and both pools went there first, as 0.2.0
    does not start without its release. Its health page: release 2026-12-07, the pool fits, 14 models; its Help
    shows salmo-snp@v0.2.0.
  - https://salmobase.org/snp/ is not served yet: the portal goes there when G says (docs/SALMOBASE.md).
- **2026-12-11: the CLA check, blocked by GitHub's new default** (every `cla` run since 2026-12-07 ended in
  `startup_failure`, with no job; 24 runs, all on pull requests #53-#62 from this repository's own branch, so no
  outside contribution went unchecked): since 2026-12-02 GitHub blocks `pull_request_target` in public repositories
  unless an Actions policy allows it (GitHub changelog, 2026-11-02 and 2026-12-02). The file, the action and its tag
  v2.6.1 are unchanged. The workflow stays on `pull_request_target`: with `pull_request`, a fork's pull request gets
  a read-only token, so the check could neither comment nor record a signature. cla.yml's header says what it needs.
  G created the policy the same day (Settings > Actions > Policies: Active, targeting only the workflow
  `.github/workflows/cla.yml`, with Restrict events allowing `pull_request_target` and `issue_comment`; AGENTS.md
  "Decided").
- **2026-12-11: version 0.2.0 set** (G: "Yes make it version 0.2.0"; the image "GitHub + ghcr.io", DECISIONS #94):
  - the four pyproject.toml files say 0.2.0;
  - the release workflow pushes the image to `ghcr.io/garethgillard/salmo-snp:<version>` and `:latest`, and attaches
    the image file, compose.salmobase.yml and smoke.sh to the GitHub Release;
  - deploy/publish_image.sh is removed;
  - the README and Help's Run it locally say how to install with Python or Docker (DECISIONS #95).
  Next, each when G says (done the same day, above):
  1. G pushes the tag v0.2.0 (and makes the ghcr.io package public, if it is private after the first push);
  2. the Orion chat rebuilds and publishes both pools with 0.2.0 and installs the image on salmobase (docs/ORION.md
     "salmo-snp 0.2.0 on salmobase").
- **2026-12-11: salmo-snp 0.2.0, the next build** (G: "the latest chromnpnet contribution tracks are ready for all
  models ... I want all of this latest data integrated into a salmo-snp build and realize. A docker image but don't
  need the nrec server anymore"): no new data release (atlantic_salmon-Ssal_v3.1-2026-12-07 and
  rainbow_trout-USDA_OmykA_1.1-2026-11-26 stay); in G's order, three pull requests: (1) the ChromBPNet base
  contributions in the Locus browser, (2) the NREC demo removed, (3) version 0.2.0 with the documentation up to date
  (installing with Python or Docker). Then G tags v0.2.0 (wheels and the image), and the Orion chat rebuilds both
  pools with 0.2.0 and installs the image on salmobase.
- **2026-12-11: the NREC demo removed** (G: "don't need the nrec server anymore, as we'll be deploying the docker
  image to salmobase (handled elsewhere)"): the `deploy` and `species-data` workflows, the VM's scripts (nrec.sh,
  update.sh, species.sh, github_deploy.sh), prep/github_release.sh, release_from_demo.sh and remote_sites.py, and
  tests/test_deploy.py; the docs say how a version goes live instead (AGENTS.md "Going live"). Left for G: the VM,
  the repository's NREC_DEPLOY_KEY secret and NREC_HOST variable, and the VM's read-only deploy key.
- **2026-12-11: ChromBPNet base contributions** (G, on the prototypes: "go with two tracks, but keep the lolipop
  points over the barplot like plotting for the predicted allele effects"): a 'Base contributions: ChromBPNet' group
  under the effects, read live from each model's tracks/ on salmobase after the page has loaded: a combined row
  stacking the tissues and a row per model, each bin's highest and lowest contribution (smoothed over 10 bp), the
  bases as letters from 300 bp, a grey line where a model has no values. The effects are lollipops, with dashed lines
  at the change the tiers count. The fSalSal1 update waits for the next big release (G, 2026-12-11).
- **2026-12-08: ChromBPNet counts in the tiers** (G: "Go with 0.5 or whatever you recommend makes the most sense given
  our results now from testing, merge it and deploy to NREC"): 1 point when any of the 14 models predicts |log2 FC|
  0.5 or more, once (weights.yaml; snpscore's rule for a set of models; DECISIONS #53); summit stays 0 (#58). The
  pool: 3,769 SNPs (0.11%), 2,250 up a tier. The pages say the rule where an effect shows (the card, the browser's
  (i), Help's three scoring pages, the methods text); the mixer has a fader for the set. G also asked for the
  documentation to be complete on the ChromBPNet data and scoring, with a tour slide ('Predicted allele effects').
  Then "a column for this in the table that we can filter on": the Table's ChromBPNet column (until then 'Scores',
  off by default) shows by default after Chromatin, sorts by the change it shows, and filters by model, least change,
  p < 0.01 and direction, all in one model (a filter only); its TSV holds the strongest model.
- **2026-12-08: release atlantic_salmon-Ssal_v3.1-2026-12-07** (built and published on Orion on 2026-12-07; checked
  here: since 2026-11-26 only `chrombpnet` added, 1,581,477 rows, and `chrombpnet_gill` removed, every other layer
  and table the same bytes; the pool's tiers as before) is named in serve.py, so the 14 models' precomputed effects
  show in the Table, on the card and in the Locus browser. Trout stays at rainbow_trout-USDA_OmykA_1.1-2026-11-26.
- **2026-12-07: the 14 ChromBPNet models' scores** (the salmo-chrombpnet chat's hand-back: every model's scores of
  the 1,581,477 public SNPs in a peak of any model, the mean of five with p-values, on salmobase; checked here: every
  file's sha256, the same SNPs in the same order in all 14, all of them in the release, the READMEs' counts). G: "Proceed
  as you recommend on all points. Aim to have a deployment on nrec complete" (DECISIONS #83-#86): one layer
  `chrombpnet` (snpdata `variant_score_set`) in the place of `chrombpnet_gill`; the Table names the strongest model with
  p < 0.01, the card lists all 14, the Locus browser a row per model in three groups. Code merged and deployed to
  NREC with the current release (the card's Predict runs all 14 with p-values); the release with the layer is built
  on Orion (ORION.md "The next build"), then named in serve.py and deployed. A 5M-SNP list with the layer, at 2 GB:
  in the PR.
- **2026-12-01**: the guided tour retaken for 0.1.0 (PR #52; on the NREC demo, main 8b08240, smoke ok). The 0.1.0
  image's memory measured (SALMOBASE.md "What it takes"): a 4M-SNP list ran out of a job's 2 GB, so a long list is
  now scored in parts (snpscore `chunk_size`: 5M in 11 minutes and 2.1 GB at 2 GB; 1M in 145 s and 1.1 GB at 1 GB).
  All 14 ChromBPNet models listed (the DevMap stages and head kidney 'not published yet' until their scorer files
  are); installs notice a model release changed in place; score files' p-values read and shown. Next, in the
  ChromBPNet chat: CHROMBPNET.md "Every model in the portal, and precomputed effects for every public SNP" (part 1:
  publish the five nulls, then the other models' scorer files and nulls; part 2: time a pilot and report the estimate
  to G, then stage 1, the 1.58M SNPs in a peak of any model). Then here: the 14 score layers in the next data release
  (layers.yaml, G), and the card showing precomputed effects first.
- **The first release, 0.1.0, is ready for salmobase** (G, 2026-11-30: the ChromBPNet predictions of the tissues and
  the ImmunoMap, not the DevMap stages, no p-values): main has the six tissue models (brain, ovary, testis, liver,
  muscle, gill) and lists the three head kidney models, which run once the ChromBPNet chat publishes their scorer
  files. No data to rebuild: the releases of 2026-11-26 and their pools fit. Next: the tag v0.1.0, the image
  published from Orion and installed on the server (docs/ORION.md "The first salmobase release"). The image of
  main 252a4b0 builds (131 MB) and passes the smoke test in a cloud session; a cloud session cannot push the tag
  (HTTP 403: only its own branch, and the API's git/tags path too), so G pushed it from his clone.
  **The GitHub Release v0.1.0 exists since 2026-11-30** (the release workflow, run 46427524237: the checks, the three
  wheels and constraints.txt, and `salmo-snp-0.1.0.docker.tar.gz`, 133 MB, sha256 94d1706c581d...). Checked from a
  cloud session: it downloads from the release's address, matches its sha256, loads, ships the nine models, and passes
  the smoke test. It was never published in salmobase's datafiles. It ran on the test server (test.salmobase.org)
  until 0.2.0 replaced it there on 2026-12-11 (above).
  **On the NREC demo since 2026-11-30** (G: "You may deploy to NREC at the same time"; main 252a4b0, PR #50): health
  ok (both species, genome local, the pool fits, the nine models with their packages), Known loci scored for salmon
  (34 s) and trout (14 s); vgll3 Met54Thr predicted on the server by the six published models (the first time 2 min,
  while the muscle model's files were fetched), the head kidney's three 'not published yet'.
- **The NREC demo runs main 491afef since 2026-11-29** (G: "OK to merge and deploy on the NREC"; the checkout's
  deploy, PRs #48 and #49): the predictions in an (i) bubble, the mean of five fold models with the folds as dots,
  the one-line install from the repository's root, and the GWAS results' Association and Locus tabs (no Overview).
  The smoke test: health ok (release atlantic_salmon-Ssal_v3.1-2026-11-26, both species, genome local, the pool
  fits, the five models with their packages), Known loci scored for salmon (37 s) and trout (13 s). The GWAS
  example, scored on the demo in 148 s, showed the four tabs, every figure of the Association tab, the Locus tab's
  plot and credible set, and the old regional-plot address redirected to the Locus tab; it was then deleted.
- **Releases atlantic_salmon-Ssal_v3.1-2026-11-26 and rainbow_trout-USDA_OmykA_1.1-2026-11-26 are named in
  serve.py** (G, 2026-11-28: "Now we need to add in the latest data that is on salmobase"; built on Orion and
  published on 2026-11-26: [ORION.md](ORION.md) "The build of 2026-11-26"): G's scoring rules with the `cne` layer, pools with coding consequences, the benchmark's v0.1 check passing (eQTL leads in tiers 1-2:
  enrichment 1.50, 95% 1.27-1.77) and the release test passing. The card's Predict button runs five ChromBPNet models
  (gill, liver, brain, ovary, testis); only gill has a score layer. `salmo-snp download` takes the pool published
  with a release instead of building one without the genome. **On the NREC demo since 2026-11-28** (G: "OK to merge
  and deploy on the nrec (previous method)": the checkout's deploy, main at b8928d0, PRs #44 to #47): the smoke test's
  health line (release atlantic_salmon-Ssal_v3.1-2026-11-26, both species, genome local, the pool fits, the five models
  with their packages) and Known loci scored for both species; a prediction made on the server for vgll3_Met54Thr
  (25:28996360 C>T) gave the five rows of a cloud session to the last digit (26 s the first time, while the models'
  files were fetched; 1 s after). The deploy removed releases 2026-11-24, trout-2026-11-24, trout-2026-11-25 and
  2026-11-25, nothing kept on the VM having been made with them: 6.3 GB free after.
- **Releases 2026-11-25 and trout-2026-11-25 are on salmobase** (G, 2026-11-25: "plan the next build using the new
  gill salmo-chrombpnet model available, and the new trout immunomap data on salmobase"; planned, built on Orion and
  published the same day: [ORION.md](ORION.md) "The build before"; Next, S3f). Salmon has the gill ChromBPNet
  model's score of 216,586 SNPs in its peaks, shown with the direction of the effect and not counted; trout has
  the ImmunoMap's head kidney, PBS and Vibrio (19 conditions, 205,722 peaks). The code named both until 2026-11-28
  (serve.py), every file checked from a cloud session. The SNP card can also run the gill model for one SNP
  (Predictions on demand).
  **The NREC demo runs them since 2026-11-25** (G: "Ok to merge and deploy"; main at bec1664, two deploys, the
  second for the Predict button's packages). Checked on the live site: the health page (release 2026-11-25, the
  model's packages installed), a Known loci run, a scored SNP's page (25:34535148 C>T: ChromBPNet Gill, less
  accessible, 0.65, top 1%) and its prediction made on the server (log2 fold change -0.65, as the release's score),
  the Locus browser's Predicted allele effects row, and for trout the release trout-2026-11-25 with the 'HK PBS'
  and 'HK Vibrio' rows and the new state in the legend. The deploy removed releases 2026-11-05, 2026-11-20 and
  trout-2026-11-13 from the VM; 2026-11-24 and trout-2026-11-24 go when the results made with them have expired.
- **Faster and simpler builds, tests and deploys** (G, 2026-11-25; [ORION.md](ORION.md) has the measurements):
  the build fetches a changed input again, copies unchanged layers and gives the same bytes for the same input;
  the tests take 2 minutes instead of 8; an install's update and the demo's deploy fetch only the files that
  changed; one deploy is enough.
- **The portal is ready to be installed on the salmobase server** (G, 2026-11-25: feature development in the cloud
  chat, building and deploying releases to salmobase in the Orion chat): it reads the published data where it is,
  and [SALMOBASE.md](SALMOBASE.md) is the Orion chat's brief. Nothing has been run on the server yet: the first
  step there is a read-only survey. Two questions wait for G (DECISIONS #67, #68).
- **The demo since 2026-11-25** (G: "make a working deployment to NREC"): main at 2e61590 (PRs #31 to #36) with
  releases 2026-11-24 and trout-2026-11-24, built on Orion and fetched from salmobase by the deploy itself
  (https://salmobase.org/datafiles/datasets/salmo-snp; every file checked on the VM, each release with its pool).
  Checked on the live site: both species' releases, the five salmon examples (2026-11-20 had one), a Known loci run
  with the Pike and ATAC summit columns, the Known SVs run, the pike lane in the Locus browser of both species, the
  published AQUA-FAANG citation on the Data page. The run's last step failed, harmlessly: it tried to rebuild the
  stale pools of the three older releases still on the VM (2026-11-20, 2026-11-05, trout-2026-11-13), which are not on
  salmobase; the workflow now leaves pools of releases the code no longer names (PR #37). The VM has 4.9 GB free,
  under the 5 GB species.sh asks for before fetching a release; from the next deploy species.sh removes the releases
  the code no longer names once no result, Design panel or saved project there was made with them (G, 2026-11-25).
  The bullets below describe the state before that deploy.
- Phase: feature work on the local install, the main product (AGENTS.md plan 4, G 2026-11-03); the live site moves
  to salmobase later. Two species since 2026-11-14: Atlantic salmon (the default) and rainbow trout (AGENTS.md Plan 7;
  the section below), finished and accepted by G; the next work is Push 3 (Next).
- main is green on GitHub (tests, user-install). The NREC demo https://158.39.75.9/snp/ (test.salmobase.org/snp/
  redirected there from 2026-11-10 but answers 404 since 2026-11-16) runs what G last had deployed (the manual
  `deploy` workflow since 2026-11-06; merges no longer deploy; cloud sessions use https://158-39-75-9.sslip.io/snp/:
  the bare IP didn't connect through their proxy). Since 2026-11-24 that is 257cdf3 (PR #30: structural variants
  scored by what they overlap; before it, from 2026-11-21, 66068dc: PRs #25 to #27, the new
  AQUA-FAANG gill and ImmunoMap tracks, scored; NCBI genes by default; tissue separators; the public pool from the
  504-fish panel's common sites, every pool rebuilt by the deploy), with release 2026-11-20
  (built, published and installed by the `species-data` workflow, 2026-11-20) and, in /srv/snpportal/releases/,
  2026-11-05 (for the results made with it) and trout-2026-11-13, each with its pool. On 2026-11-08 the VM had hung
  (Active in NREC, nothing answering on 22 or 443) until G hard-rebooted it; the cause is unknown (its console log
  would say): with 2 GB RAM and 1 vCPU, a 4 GB flavor is the fix if it hangs again.
- The data for real use: the GitHub Releases data-2026-11-20 (`bash tools/get_data.sh`; its pool included) and
  data-trout-2026-11-13 (`bash tools/get_data.sh trout-2026-11-13`); not on salmobase yet. Release 2026-11-20 =
  2026-11-05 with the unified peaks v3 (328,894 peaks, 27 conditions: gill and the ImmunoMap's head kidney added), so
  533,163 motif sites (512,745) and more in-peak evidence: of the 1,622,674 public sites, 8,145 gain evidence and
  none lose any; 8,026 move up a tier (tier 1: 7,190 -> 7,591; tier 2: 103,732 -> 110,358), 7,260 of them with an
  active state in head kidney or gill. data-2026-11-05 stays for installs that name it.
- Since 2026-11-23 salmobase's unified peaks are v5 (gill and head kidney states from retrained models; the same
  peaks), and the Locus browser's state tracks show them, while release 2026-11-20 scores with v3: the next release
  closes the gap (Next, S3c).
- Work happens in cloud sessions, on a branch with a pull request (AGENTS.md "Cloud sessions"); G merges.

## Rainbow trout (2026-11-12, G: a second species, with a species bar)
Built on the session branch, for G to inspect before anything is deployed (AGENTS.md Plan 7, DECISIONS #38-#45):
- [x] `snpdata/rainbow_trout/layers.yaml` and `tracks.yaml`: USDA_OmykA_1.1; AQUA-FAANG peaks and states (17
  conditions), blacklist, LORe, Ss4R, synteny, 603 signal tracks (19 conditions and 733 tracks with the ImmunoMap, from
  the release after trout-2026-11-24); Ensembl 116 genes, regulatory build, GERP, orthologs;
  NCBI models; JASPAR motifs; EVA rs IDs; public frequencies from the Maryland low-pass study (ENA PRJEB109732)
- [x] snpdata: manifest `species`, named chromosomes (Y), pooled cohort frequencies, downloads that resume, a
  build-time example list; snpscore: assembly names and the pool's sites from the release
- [x] Portal: species bar (cookie), one release per species (also on a server: `SNPPORTAL_RELEASES_DIR`), wording per
  release, the Data page from the release, `salmo-snp download --species`, vendor names Omy<chr>p<pos>
- [x] Tests: `tests/fixture/rainbow_trout`, snpdata, snpscore and portal tests for the second species
- [x] On the NREC demo (2026-11-14; PRs #14-#16): the `species-data` workflow built trout-2026-11-13 and its pool on
  GitHub's runners (about 4 h; the cohorts over parallel byte ranges, `prep/remote_sites.py`) and sent them to the VM
- [x] (G, 2026-11-14; `tools/get_data.sh trout-2026-11-13` tested from an empty data folder) The GitHub data prerelease data-trout-2026-11-13 (`bash snpdata/prep/release_from_demo.sh` on G's Mac), for local installs (`tools/get_data.sh trout-2026-11-13`):
  needs G's Mac (`POOL=1 bash prep/github_release.sh release/trout-2026-11-13`; cloud sessions may not create
  Releases), with the release copied from the VM (the Mac has no trout build): `GENOME=<genome> POOL=1 bash ...`
- [x] Deploy loose ends (2026-11-14): the deploy workflow rebuilds the stale pool of every species (`update.sh pool
  <version>`, tested on a mock of the VM's folders; trout's needs the data prerelease above); `deploy/nrec.sh` with
  two releases dry-run with stand-in ssh and rsync (a real run still needs G's Mac)
- [x] Known loci from the publications (2026-11-13): 11 rows, gene regions and QTL windows; `snpdata build --reuse`
- [x] `deploy/species.sh`: the demo fetches another species' release from the GitHub data release
- [x] G looked at the trout side on the demo (2026-11-14): good in its current form, the known-loci example and the
  catalogue included. Still open, when wanted: SNP rows with effect alleles for the catalogue (#38), expression
  (#44). The guided tour stays salmon only (G, 2026-11-14)

## Next
**Scoring first** (G, 2026-11-21: after the data to visualise, the scoring of the SNPs matters most: customisable, with
a good starting point learned from other projects; G, 2026-11-22: the research before anything else, one thing at a
time, to stay inside the usage allowance). The research is done: [SCORING.md](SCORING.md). In order:
- [x] S0 How ENCODE, GTEx, FarmGTEx, livestock breeding and aquaculture score or prioritise variants: six reviews, 51
      papers re-checked in PubMed, options A-D and a recommendation for G (SCORING.md; DECISIONS #49-#53)
- [x] S1 Our own measurements on release 2026-11-20 (SCORING.md section 6; 2026-11-22): eQTL leads are in tiers 1-2
      1.5 times as often as matched controls under both control designs, with no gradient across tiers; the score
      ranks them no better than distance to the gene start; no option of DECISIONS #1, #2 or #5 changes the benchmark
      measurably. The molecular-QTL leads cannot calibrate weights: S3 and S6 are what can. And what a user can
      customise today, with the gaps an audit demonstrated
- [ ] S2 The benchmark as the literature asks: controls matched on distance to the gene start, LD and gene density; a
      distance-only baseline; held-out chromosomes; enrichment per tier and per layer; a locus-level test; a
      random-annotation control. And benchmark files in every install: none has them, so Methods shows no benchmark
      (a run takes 5 to 38 s and at most 38 kB, so it can be built with the pool)
- [x] S3 An independent test: the age-at-maturity GWAS (Sinclair-Waters 2020; SCORING.md section 6; 2026-11-24).
      94% of its 512,397 SNPs moved to Ssal_v3.1. Lead SNPs of the 116 signals are in tiers 1-2 1.51 times as often
      as matched SNPs (0.95-2.33), carried by coding sequence (2.65, 1.50-4.42), not chromatin state (0.81). The
      prior slope fitted to the GWAS is 0.05 to 0.15, and 0.5 fits worse than a flat prior. Array tags, so it cannot
      test the chromatin weights. The fitting script is the prototype of S7's report from a user's own GWAS
- [x] S3b Two layers of evidence built (G, 2026-11-24; SCORING.md section 6; salmon and trout): `pike`, the sequence
      aligned to northern pike with alignment gaps of up to 50 bp closed (16% of public SNPs; eQTL leads 1.6 to 1.9
      times; the tests of the base itself, of identity and of the duplicate copies improved nothing, closing short
      gaps did), and `summit`, the nearest ATAC summit inside a robust peak with its distance, signal and rank (no
      gain at eQTL leads over the peak itself). Both are terms with weight 0: in the Table, the card and (pike) the
      Locus browser, never counted, until G sets them (DECISIONS #54, #58). They reach the data with the next release
- [x] S3c The next release of both species, built on Orion and published to salmobase (G, 2026-11-24: builds run
      there from now on; the brief, with the build's contents and checks: [ORION.md](ORION.md)). It brings the two
      layers, the Synchrosmolt whole-genome set, the known SVs and their examples, and for salmon the unified peaks
      v5: salmobase replaced the gill and head kidney states on 2026-11-23 (retrained models, the same 328,894
      peaks), so the demo scores with v3 states while its browser tracks already show v5. And the three examples
      release 2026-11-20 lost (public 50k, chip and GWAS: its build never ran prep/make_demo.sh, so the demo has
      offered only Known loci since). It can also take the ChromBPNet scores if it waits for them.
      Built on Orion on 2026-11-25: `2026-11-24` (18 minutes) and `trout-2026-11-24` (15 minutes), every check
      passed (ORION.md "On Orion": what was fixed, and the two results explained). Published the same day on
      salmobase, https://salmobase.org/datafiles/datasets/salmo-snp (links in salmobase's share on Orion, then
      rsync: `prep/orion_publish.sh`), tested before and after; serve.py `DATA_URL` defaults to it, so installs,
      `tools/get_data.sh` and the demo's species.sh fetch from there (ORION.md "Hosting on salmobase"). On the NREC
      demo since 2026-11-25
- [ ] S3d A missense effect score, on Orion: the plan is [MISSENSE.md](MISSENSE.md) (a protein language model on one
      GPU, SIFT 4G as the cross-check; 80,820 public missense SNPs; checked against rarity in the 504 fish);
      G's choices: DECISIONS #59
- [ ] S3f The build after that (G, 2026-11-25; planned in [ORION.md](ORION.md) "The next build", with what was
      measured for it). For salmon the layer `chrombpnet_gill`: the gill ChromBPNet model's prediction of what the
      alt allele does to accessibility, for the public and Synchrosmolt SNPs inside its training peaks first
      (216,592; every site, 9,288,186, later: G), shown and not counted. For trout the ImmunoMap from the unified
      peaks v6 (head kidney after PBS and Vibrio: 19 conditions, 205,722 peaks; 350,142 public SNPs in a peak with a
      head kidney state), its tracks in the Locus browser (733 signal tracks), PBS's summits, and `motif` computed
      again (1,083,423).
  - [x] G's answers (DECISIONS #60 to #64, 2026-11-25): the score and, for now, a smaller set; users' own SNPs stay
        'not scored'; trout head kidney counts; `Weak_accessible_chromatin` is a weak state; Vibrio's summits only
        if a merged peak call is quick to make
  - [x] The effects track G asked for ("make sure we have that useful track from chrombpnet to show effects"): a
        score file may carry the signed `effect` and its own `percentile`; the Table and the card show an arrow, and
        the Locus browser a row of ticks per model, up and red where the alt allele is predicted more accessible,
        down and blue where less. Tested on real predictions: the model's own scorer, run in a cloud session,
        scored the fixture's 697 SNPs in gill peaks (its 44 test SNPs there matched the published scores)
  - [x] The repository prepared (one pull request): the `chrombpnet_gill` layer in the salmon registry; the trout
        registry's 19 conditions, PBS's peak file, wording and samples; `rainbow_trout/tracks.yaml` regenerated; the
        new state's weight, colour and legend; both fixtures and the tests
  - [x] Predictions on demand (G, 2026-11-25: "see the effect with a button in the snp card ... on demand from the
        server"): the SNP card's button runs the gill model for that one SNP and shows the effect and the two
        predicted profiles; numpy and onnxruntime as an optional extra; the model's files from salmobase on first
        use (snpportal/README.md "Predictions on demand"). The predictor matches the model's 200 published test
        SNPs. On the demo after two deploys: the first brings the new update.sh, the second the packages
  - [x] A release builds without the score file when it is not published yet (fetch says so, build leaves the
        layer out): G, 2026-11-25, the build "might not include chrombpnet scores"
  - [x] The score file, from the ChromBPNet work on Orion: published on 2026-11-25 at 13:01 GMT, 216,586 SNPs
        with score, effect and percentile
  - [x] The builds on Orion, published as 2026-11-25 and trout-2026-11-25 (2026-11-25, 13:11 GMT); the checks of
        ORION.md's tables from the published files (every row count as planned; `motif` for trout exactly the
        1,083,423 predicted; the salmon pool's tiers unchanged to the SNP); the installer's download with every
        checksum; serve.py names the two releases
  - [x] The NREC demo deployed (2026-11-25, G: "Ok to merge and deploy"; twice, the second for numpy and
        onnxruntime) and checked live: Where things stand
  - [ ] Later (G, 2026-11-25): the gill score of every public and Synchrosmolt site (9,288,186; about 35
        GPU-hours); other tissues' models as they are released
- [ ] S3g Gene regions from NCBI RefSeq as well as Ensembl (G, 2026-11-27: "For the gene region, this should be based
      on the NCBI annotation (or a combination, check and fix)"; then "Leave the switch to NCBI as a task for the main
      chat later"). Today the `region` layer (the Overview's Gene region bars, the Table's column, and the coding,
      splice and UTR terms of the score) is built from Ensembl 116 alone; the Locus browser already shows RefSeq first.
      Checked on release 2026-11-25's public pool (3,436,671 sites): CDS 73,579 by Ensembl, 64,906 by NCBI, 84,923 by
      either; 11,345 CDS by NCBI only (4,056 of them intergenic and 3,823 intronic by Ensembl) and 20,017 by Ensembl
      only; intergenic 1,258,631 by Ensembl, 1,531,354 by NCBI, 1,112,339 by both. So NCBI alone would lose Ensembl's
      CDS; the likely fix is `region` from both annotations, each SNP the most severe class of either (snpdata
      read_gff3_regions over two sources), in the next release built on Orion. It changes scores (more CDS, UTR and
      splice SNPs), so it needs G's OK (a biology file) and the pool rebuilt; the page notes then say "Ensembl 116 and
      NCBI RefSeq"
- [ ] S3e Still to ask or get: allelic imbalance in the 12 fish from the Orion repository (the truth set the summit
      rule and the ChromBPNet scores need); the large gill eQTL set, if its authors share it
- [x] S4 G's decisions on the order of the evidence (2026-11-26: the questionnaire and the scoring chat's hand-off;
      DECISIONS, AGENTS.md "Decided"): weights.yaml (weak states split, pike 1 only where nothing is constrained,
      synonymous 1, constrained = GERP or a pike CNE), the `cne` layer for both species (snpdata/cne.py; DECISIONS
      #74), pools built with the genome so that they carry coding consequences (#75), the tie-break (#7), the
      benchmark's v0.1 check (4b) in its output and the release build, the mixer's bounds 0-99 with one decimal place
      (#69), and the NREC demo from the Docker image (#76). Built on Orion on 2026-11-26 as releases
      atlantic_salmon-Ssal_v3.1-2026-11-26 and rainbow_trout-USDA_OmykA_1.1-2026-11-26, named in serve.py on
      2026-11-28: salmon's pool, with coding consequences, has tiers 1-4 of 0.98 / 5.03 / 19.25 / 74.74%.
- [ ] S5 The GWAS prior calibrated per tier, its range shown, with a flat prior and a cap (#51). The slope is G's 0.3
      (2026-11-26), and the uniform prior is shown beside it; the calibration per tier and the cap wait for S6.
- [ ] S6 Evidence at the base (ChromBPNet done 2026-12-08; allelic imbalance to come): the ChromBPNet scores and allelic imbalance in the 12 fish (both from the Orion
      repository, docs/CHROMBPNET.md), tested for what they add among SNPs inside peaks; then a bonus G sets (#53)
  - [x] The ChromBPNet test (2026-12-08, SCORING.md section 6): the 14 models' held-out effects at 152 eQTL and 288
        caQTL leads inside peaks, peak strength held fixed. Nothing at eQTL leads; caQTL leads support changes
        from 0.5 and the direction from 0.2. G chose the bonus the same day (#53): 1 point from 0.5 in any model,
        once, as Claude recommended; the summit rule stays 0 until per-site allelic imbalance (#58)
  - [x] The bonus built (2026-12-08): weights.yaml `chrombpnet: 1`, `variant_scores: {chrombpnet: {min_score: 0.5}}`;
        `score.scored` counts a set once when any model meets its rule; the mixer's set fader; the texts
  - [ ] The significance of a ChromBPNet effect (G, 2026-11-29, DECISIONS #80): empirical p-values against a
        dinucleotide-shuffled null, as Marderstein, Kundu et al. 2025 made them with variant-scorer. The request is
        docs/CHROMBPNET.md, "Significance". When the nulls are published, the card's predictions and the score
        layers show p (lib/predict.py reads `scorer/null.npz`; snpdata reads `pvalue` and `jsd_pvalue`). G chose
        P < 0.01 marked (#81) and the mean of five folds on the card and in the layers (#82), 2026-11-29
  - [x] The card's predictions ready for every model (G, 2026-11-30: "plan to show the different fold tests from all
        available models we'll have when all the training is finished. Replace the barplots with the dots and mean
        lines for the fold changes"): a row per model, its five fold models' log2 fold changes as dots and their mean
        as a line, every row under one axis; the notes in an (i) at the top, the profiles in a closed fold, the
        button's label without the list of models
  - [ ] When the 27 condition models are trained, a click runs 135 fold models: about 47 s on 4 cores (0.35 s each,
        2026-11-29), and the first fetches about 3.4 GB of model files (125 MB a model). To decide then: all at once,
        a tissue at a time, or the job's focus first
- [ ] S7 Customisation: a supported own-weights file, named profiles, the rules stated in every export, and an
      enrichment-per-tier report from the user's own GWAS. Still to do: named profiles in the portal and the
      enrichment report
  - [x] Your own tier rules in the browser (G, 2026-11-26; DECISIONS #69-#71): the Tier rules mixer on the Score page
        and every result (a fader and a number box per term, the cut-offs, the chromatin states; upload a weights.yaml,
        download the standard one), kept in the browser, sent with new lists; on results it previews the tiers and
        applies them (the job tiered again from its evidence)
  - [x] The gaps the audit demonstrated (SCORING.md section 6; fixed 2026-11-26, G: "Fix the gaps now first"): an
        edited weights.yaml is checked first (`snpscore rules`, `salmo-snp rules`, the portal's system check), each
        mistake named by its key; the portal leaves out a public background scored with other rules and says so;
        a Design panel keeps its first source's rules, refuses a list scored with others, and saved versions keep
        theirs (a download is no longer tiered again); an own copy (`salmo-snp rules --copy`, the data folder's
        weights.yaml, or SNPSCORE_WEIGHTS) outlives an update; annotate, sv, pool, benchmark and gwas name their
        rules (validation.json `rules`, Parquet metadata, the pool's stamp, the benchmark's head, gwas.json)
- [ ] S8 What the pages tell users about the score (SCORING.md section 5). Done from it: the AQUA-FAANG citation is
      the published paper in both layer registries and on the Data page (G, 2026-11-24: Baudement et al., Nat Ecol
      Evol 2026;10:1959-1981, doi:10.1038/s41559-026-03171-6); releases carry it from the next build
Queued behind it, to run only when G says (cut off twice by the usage limit): a survey of other work (stale texts and
the guided tour, the live demo for both species, speed with the larger pool, handover, unused public data, bugs in
the week's changes).

The Docker image as the deployed unit (G, 2026-11-26): built for each vX.Y.Z tag (release workflow). Since 0.2.0 (G,
2026-12-11) it is pushed to ghcr.io and attached to the GitHub Release, not published in salmobase's datafiles. It
is pulled by salmobase's server and by users' own Docker installs (`salmo-snp-server local`; the README's "With
Docker"). 0.2.0 runs on salmobase's test server since 2026-12-11; still to do: the first install on salmobase.org,
when G says.

Builds, tests and deploys (G, 2026-11-25: faster and simpler for the next releases; builds in the Orion chat from the
plan in [ORION.md](ORION.md), the data synced to salmobase, the app to move there from NREC):
- [x] `snpdata fetch` downloads a salmobase input again when it has changed; a build copies unchanged layers from the
      release before (one built by the same code) and writes layers in a full row order; each step's seconds in the
      log; the plan and the five steps of a build at the top of ORION.md
- [x] `tools/check.sh`: the four suites side by side, the page tests on every core: 2 minutes instead of 8
- [x] `salmo-snp download` and the demo's species.sh fetch only the files that changed (from 2026-11-24 to
      2026-11-25: 5 of 37)
- [x] The demo's update.sh runs the new commit's own steps: one deploy is enough
- [x] The deployment option to the salmobase server, prepared (G, 2026-11-25; DECISIONS #65): the portal reads the
      published data in place from one setting (releases, genomes, tracks, model files), one start script for a
      container or a virtual environment (`deploy/server.sh`), a read-only survey of the server, and the brief
      [SALMOBASE.md](SALMOBASE.md). Tried on a mock of the server's folders made from the published releases, as a
      plain process and as the container with the data mounted read only
- [x] One scripted test (#66): `tools/smoke.sh` for a running portal, `prep/release_test.sh` for built releases
      before they are published, and at the end of the NREC deploy workflow
- [x] The portal beside salmobase's own site on one host name (2026-11-25): what the live site shows from outside
      (Apache on Debian in front of salmobase's Django; `/snp/` free), its own cookie names and path, frame and
      no-index headers, and a trial behind Apache with a stand-in for salmobase's site (SALMOBASE.md)
- [x] The install fitted to how salmobase really runs (its GitLab repository, 2026-11-25): Docker Compose with
      Apache inside its `app` container, so the portal is a container of its own on salmobase's network
      (`deploy/compose.salmobase.yml`) and one block in salmobase's Apache file sends `/snp` to it; tried with
      salmobase's real Apache file
- [ ] The merge request to salmobase's repository with the block for `/snp` (`deploy/salmobase-snp.patch`; pushed
      from a clone with a GitLab login, accepted by G)
- [ ] On the salmobase server, by the Orion chat when G says: the survey, the portal's container on the test
      server, salmobase's `app` container replaced once the merge request is in, the smoke test, then the live
      server (SALMOBASE.md)
- [ ] Later (G, 2026-11-25): navigation between salmobase's pages and the portal
- [ ] Which release is current said by the publisher (`latest.json`, one version per species) for the live app (#67)
- [ ] The build chat's hand-back (#68)

Structural variants (G, 2026-11-24): users score SVs (any regions: an SV VCF, BED, a table or pasted chrom:start-end
lines) on the Score page's Structural variants tab, each scored by what it overlaps with the SNPs' rules (`snpscore
sv`; a 1-bp SV scores as a SNP at that base), shown on the same Overview, Table, card, report and exports; the known
loci gain 6 salmon SVs (Stenløkk 2022 inversions, Bertolotti 2020 farmed-vs-wild outliers) and 2 trout ones (the Omy05
double inversion, the Omy17 inversion); examples Known SVs and SVs (synthetic, 300 made by the build). The catalogue
and examples come with the next releases: trout-2026-11-24 (the `species-data` workflow, 2026-11-24) and the next
salmon release, built on G's Mac with the Synchrosmolt whole-genome set (PR #31) and the evidence layers G is adding
(G, 2026-11-24: the build waits for them; serve.py RELEASE stays 2026-11-20 until then). G's questions:
DECISIONS #55-#57.

Built outside Push 3 (G, 2026-11-14 and -15): the Locus browser moves and zooms with the mouse, with a margin and a
marker line that pins to a base (PR #18); the user's own BED tracks in the Locus browser and as a Table filter,
never scored (mytracks.py). New AQUA-FAANG data (G, 2026-11-20): the salmon gill ATAC-seq of 2026 and the ImmunoMap
(head kidney after immune stimulation) as Locus browser tracks (PR #25), then scored: release 2026-11-20 counts 27
conditions (unified peaks v3; the ImmunoMap's mixed label weak; disease_resistance = head kidney, gill and liver), built,
published as data-2026-11-20 and installed on the demo by the `species-data` workflow, no Mac needed. NCBI RefSeq is
the default gene lane; thin lines separate the tissues in the chromatin drop-downs. The public pool (G, 2026-11-21,
DECISIONS #15) takes the 504-fish panel's 3.44M common sites (MAF >= 0.05, all 29 chromosomes) instead of the 12-fish
VCF's 1.6M (70 on chromosome 10), built in parts of at most 1.5M sites so 4 GB is enough.

Push 3, for industry users (G, 2026-11-04; specs in ROADMAP.md "Push 3", boxes in step 9). Merged: I1-I5, I7-I12, I15,
I17, I18 (PR #2, 2026-11-05); mixed purposes (I8), Primer3 and Agena files (I14), the ICSASG_v2 conversion (I19), the
salmobase container, health and release checks (P8.4, P8.5) (PR #3, 2026-11-06); the Ssal_v3.1 <-> fSalSal1
conversion code (I19, PR #7, 2026-11-06; its data is postponed, G 2026-11-06: see 5). What remains:
1. **G's answers** (DECISIONS.md #25-#37 for Push 3, and #1-#5 for the tier rules, I6): every new threshold and preset
   is PROVISIONAL until then. #34 and #36 (chip placement by flank) are answered for now (G, 2026-11-05), to revisit.
2. **Done in release 2026-11-20** (the `species-data` workflow): liftover_icsasg_v2.parquet (I19, 735,344 blocks); no
   fSalSal1 alignment (postponed: build skips the fSalSal1 tables without its PAF). The I18 check against a real
   ICSASG_v2 Axiom manifest still waits for one; its counts settle DECISIONS #34 and #36.
   **Next release**: the Synchrosmolt parents' whole-genome set (`synchrosmolt_af`: 3,993,949 SNPs, 112 fish,
   replacing ENA PRJEB114348; publishing its frequencies agreed, G 2026-11-24). Its VCF isn't online: fetch reads
   it from `snpdata/data/private/` (layers.yaml `local`), so salmon releases are built on G's Mac (G, 2026-11-24):
   the `species-data` workflow's runner lacks the file (fetch skips it, build fails). To build there, host the
   sites file fetch makes (frequencies only) and give the source a `url`, and drop that source's `sites_only` and
   `count_gt`: counting genotypes in a file that has none writes every frequency as NULL without an error.
   **Since later that day the builds go to Orion (G, 2026-11-24; [ORION.md](ORION.md) is the brief): the steps
   below still say what a build needs, wherever it runs. Since 2026-11-25 the releases are published on salmobase,
   not as GitHub data releases (S3c).**
   **Handover for the next releases (SV session, 2026-11-24). G builds the next salmon and trout releases locally
   on his Mac (G, 2026-11-24):**
   - What main already has (PRs #30-#32): SV scoring, live on the demo since the deploy of 257cdf3; the 6 salmon and
     2 trout SV rows in the catalogues; and in every build, demo/known_svs.tsv (the catalogue's `type` sv rows) and
     demo/svs_demo_SYNTHETIC.tsv (300 SVs, layers.yaml `demo_svs`). serve.py names salmon 2026-11-20 (#32; built
     before them) and trout-2026-11-24 (not built yet). No GitHub data release data-2026-11-24 was made: the salmon
     `species-data` run of 2026-11-24 was cancelled before publishing, to wait for the Synchrosmolt set and G's
     new layers.
   - Salmon, on G's Mac (after G's new layers are merged): `snpdata fetch`, then `snpdata build --out
     release/<date>`. fetch keeps any file already in data/raw, so first check that the inputs are current:
     delete `data/raw/AtlanticSalmon_unified_peaks.bed`, so that fetch takes salmobase's v5 (2026-11-23; sha256
     627534ad...; release 2026-11-20 had v3, 8190b375...).
     The layers of PR #29 need nothing by hand: fetch adds `narrowPeak/` (27 MACS2 peak files, 400 MB) and
     `Ssal_A_to_Eluc.aligned.bed` (made from the 90 MB depth track). Expect `pike` 1,226,940 rows and `summit`
     2,468,735 (trout: 1,192,301 and 1,257,737, from 17 peak files). Then `snpscore pool
     --release release/<date> --memory 8GB` and `POOL=1 bash prep/github_release.sh release/<date>`.
     Then bump serve.py RELEASE to <date>, merge and run `deploy`: deploy/species.sh fetches data-<date> and makes
     it the default.
   - Check the salmon release before publishing:
     - manifest `catalog.rows` 46; demo/ holds known_loci.tsv (40 rows), known_svs.tsv (6) and
       svs_demo_SYNTHETIC.tsv (300);
     - synchrosmolt_af has 3,993,949 rows with ns 112;
     - `snpscore diff <2026-11-20> release/<date>` lists only the intended changes (with PR #29: `pike` and
       `summit` added, and `chromatin` changed in the gill and head kidney states);
     - catalogue row `hubsmolt_ssa14_50815335` takes its effect allele (A) from the Synchrosmolt parents' minor
       allele: check that A is still the minor allele in the 112-fish set.
   - Trout, on G's Mac too: `snpdata fetch --layers rainbow_trout/layers.yaml --data data/rainbow_trout/raw`
     streams the three ENA cohort VCFs (7, 16 and 55 GB; frequencies kept), then build as above, with
     `--out release/trout-<date>` (and the same layers file and data folder). Then bump RELEASES and deploy.
     Memory: the `species-data` run of 2026-11-24 (rainbow_trout) failed on GitHub's runner. Its cohort jobs passed,
     but the build ran out of memory: DuckDB hit its 12.4 GiB default (80% of the runner's RAM) reading the pooled
     `public_af` cohorts, just after `flank_variants` (46,593,552 rows). That reader is unchanged since the passing
     run of 2026-11-13, so the cause is the runner or a newer DuckDB 2.x.
     - On the Mac, DuckDB's default is also 80% of RAM, so a Mac with 16 GB can fail the same way.
     - The fix that lets it spill to disk: give build's connection a memory limit and a temp directory, and set
       `preserve_insertion_order=false`. It is also needed before the runner can build trout again.
3. **Phase 2 rest**: the vendor round trip with real Axiom files from a partner (I13); LD-aware thinning (I14, #19).
4. **Phase 3**: variant-score layers (I16): ChromBPNet first (G, 2026-11-21), in its own repository on Orion
   (docs/CHROMBPNET.md); then DeepFARM retrained and a CADD-like score.
5. **Phase 4 rest: fSalSal1, as one update** (G, 2026-12-10; postponed since 2026-11-06). A salmo-snp version
   whose salmon release is built on fSalSal1, every layer made there (I20). AQUA-FAANG's re-analysis is on salmobase;
   the other layers, ChromBPNet first, are to be made again. The plan is docs/FSALSAL1.md, and G's questions are
   DECISIONS #87-#93. The conversion code (I19, merged and tested) then converts Ssal_v3.1 and ICSASG_v2 lists to it.
   Held for the next big release (G, 2026-12-11).
6. **On hold** (G, 2026-11-04): genome comparison (G is asking the users what they need; DECISIONS #28) and a shared
   company server with accounts (one user per install, who shares results as files).
7. **Backlog**: the other open boxes below, and the questions in DECISIONS.md.

## Step 0: decisions and contract
- [x] Assembly Ssal_v3.1, chromosomes named 1-29 (same as AQUA-FAANG and Ensembl)
- [x] Coordinates: BED for layers, 1-based `pos` for SNPs
- [x] Release format and layer registry (README, layers.yaml)
- [x] Test fixture: chr21 32-34 Mb (Ensembl "vgll3", the ohnolog), chr25 28.5-29.5 Mb (maturation vgll3, unnamed in Ensembl), chr26 14-16 Mb (nae1, IPN QTL), chr1 110-111 Mb (LORe)

## Step 1: first layers and annotate
- [x] Layers: chromatin (21 conditions; 27 from release 2026-11-20), blacklist, LORe, nearest gene
- [x] `snpscore build` and `snpscore annotate`
- [x] Genome-wide check: 45,802 active-TSS and 78,424 active-enhancer peaks, as in the paper
- [x] Speed: 54K SNPs in 3 s, 1.6M SNPs in about 1 min (with all step 3 layers so far: 50K in 4 s, 1.6M in 94 s)

## Step 2: benchmark harness
- [x] Known loci positive set: `benchmark/known_loci.tsv` (vgll3 missense x2, six6 lead x2, bco1l lead x2; published ICSASG_v2 SNPs lifted to Ssal_v3.1)
- [x] Positive set: nf-rasqual caQTL/eQTL lead SNPs (`--positives molqtl:ca molqtl:e --by-tissue` -> release `benchmark_molqtl.tsv`; controls matched on gene distance and public MAF, 95% intervals; Methods figure)
- [x] `snpscore benchmark`: share of positives vs controls matched on gene-distance bins, per layer, region class and tier; output goes in the release folder

## Step 3: remaining layers (one change each)
- [x] Ensembl 116 regulatory build (counts towards tiers only where AQUA-FAANG has no peak)
- [x] Stand-in: genic region class from Ensembl 116 GFF3 (CDS, splice region, UTR, non-coding exon, intron)
- [x] Coding consequences, VEP-lite (P4.5): missense/synonymous/stop/start/splice donor-acceptor from the canonical CDS and the genome; matches Ensembl VEP REST 116 (200/200 random public CDS/splice SNPs; 585/585 terms on an enriched sample incl. codon 1 of non-ATG starts)
- [ ] SIFT4G (or another missense deleteriousness score)
- [x] GERP constrained elements (Ensembl 116 65-fish alignment; `fetch` decodes the bigBed)
- [ ] Enhancer-CNEs
- [ ] Ohnolog pairs and element duplication class (shared / alignable-only / exclusive)
- [x] molQTL from the public nf-RASQUAL lead-SNP tables (Push 2 R4, weight 0)
- [x] ImmunoMap (salmobase, 2026-11-18) and the re-made gill ATAC-seq: Locus browser tracks, not scored (2026-11-20)
- [x] Score gill and the ImmunoMap (G, 2026-11-20; DECISIONS #47): unified peaks v3, 27 conditions, release 2026-11-20
  built and published by the `species-data` workflow (atlantic_salmon)
- [x] TF motif disruption (JASPAR 2024, G's rule of 2026-10-19: 'More public data' below)
- [ ] DeepFARM scores (agree redistribution first): now I16 (G retrains it)
- [x] Assay axis, part 1: variants within 35 bp (public 12-fish VCF), A/T-C/G flag
- [x] Assay axis, part 2a: GC, repeat share, homopolymers, N, TOP/BOT from the genome (P6.2, R2)
- [ ] Assay axis, part 2b: probe-flank uniqueness / paralog cross-hybridisation (P6.8; needs an aligner or k-mer index): now I10

## Step 4: tiers and release v0.1
- [ ] G decides: which states count as active; trait presets (trait -> conditions). Brief with options: DECISIONS.md
- [x] Tier rules and weights in `weights.yaml`, applied by `snpscore annotate --trait` (values provisional)
- [ ] Genome-wide release v0.1; benchmark passes thresholds set in advance

## Step 5: portal MVP (snpportal/)
- [x] Upload -> sortable, paged table -> TSV download
- [x] Trait/tissue selector and tier column (re-tiered per request, no re-annotation)
- [x] Delete old results automatically (on upload and download, after 24 h)

## Step 6: evidence card, genome view, filters, vendor export
- [x] Evidence card per SNP (21-condition state strip, gene, flags)
- [x] Genome view: server-rendered locus browser with live salmobase tracks, plus deep links to salmobase JBrowse and Ensembl
- [ ] Optional: embed salmobase's jbrowse_react bundle once merged into salmobase
- [x] Filters (tier, trait preset, region class, flags)
- [x] Axiom/Illumina/KASP flank export with TOP/BOT, sidecar provenance and vendor rules (P6.4, R2)

## Step 7: one repository, a static data release and a container (G, 2026-10-28; plan in ../AGENTS.md)
- [x] One private GitHub repository, salmo-snp, with both histories in snpscore/ and snpportal/; PolyForm Noncommercial licence
- [x] Move the release build (fetch, build, layers.yaml, tracks.yaml, prep/, the known-loci catalogue) to snpdata/;
      snpdata imports snpscore for the motif scoring and file readers, never the other way round
- [x] Weights out of the release: the public pool's tiers and background summaries become a cache built from the release
- [x] Portal-only code (locus browser data, Design panel, exports, the track registry reader) moves to snpportal/lib/
      (the bigWig reader stays in snpscore: the genome reader is built on it; GWAS fine-mapping stays too, with `snpscore gwas`)
- [x] One AGENTS.md per folder (CLAUDE.md imports it) instead of the duplicated notes; CI runs both test suites and
      rejects data files outside tests/fixture
- [x] Deploys to NREC (update.sh, GitHub Actions; both keys set up 2026-10-29): on every merge until 2026-11-06, since
      then only when G asks (the manual `deploy` workflow)
- [x] Gene models: a representative Ensembl isoform, expandable to every Ensembl and NCBI RefSeq isoform
      (transcripts_ncbi layer, in release 2026-11-03)
- [x] environment.yml (conda-forge, python 3.8) for development
- [x] The salmo-snp package (snpportal/pyproject.toml): `salmo-snp download` (SHA256SUMS, written by snpdata build) and
      `salmo-snp serve` (127.0.0.1). The public site keeps gunicorn behind Caddy (no `--public` mode needed yet)
- [x] Local install hardened after a newcomer test (2026-11-03): duckdb<2; snpscore.release.check (serve, annotate,
      download and publish refuse a damaged release); genome downloaded with the release (no positions sent for
      sequence checks); platform data folder, results kept until deleted (SNPPORTAL_LOCAL); salmo-snp info; download
      from a URL or a folder; snpdata publish (releases/ + raw/ mirror) and fetch --mirror; CI user-install job
- [x] release/2026-11-03 rebuilt cleanly (with transcripts_ncbi)
- [x] release/2026-11-05 (adds flank_keys, I18; the first built with Python 3.12 and DuckDB 2: the Bgee table is
      grouped per library first, as DuckDB 2.0's count(DISTINCT) spilled 210 GB); serve.py RELEASE names it
- [x] Temporary data hosting: GitHub Releases data-2026-11-03 and data-2026-11-05 (snpdata/prep/github_release.sh;
      tools/get_data.sh); delete them once the data is on salmobase
- [x] Cloud sessions: tools/cloud_setup.sh (SessionStart hook in .claude/settings.json), AGENTS.md "Cloud sessions"
- [ ] Host the published folder (`snpdata publish --raw`: releases/, latest.json, raw/) on salmobase's Apache and set
      serve.py DATA_URL; the nf-RASQUAL and 504-fish layers only once their owners agree to redistribution
- v0.1.0 tag (G decides when; release.yml builds the three wheels): now step 9's I4
- [x] Dockerfile for salmobase (snpportal/deploy/Dockerfile; README "salmobase container": the Apache lines); built and
      run in a cloud session. Still to do with salmobase's admins: the host, the volumes and the button
- [x] Before the repository goes public: the fixture's nf-RASQUAL and 504-fish cuts stay (redistribution agreed with the
      authors, G 2026-11-10); no synthetic stand-ins needed

## Step 8: platform, pool and sharing (review of 2026-11-04)
- [x] Off end-of-life versions (G, 2026-11-04: the newest that suit). Python 3.8 had had no fixes since 2024-10-07
      and Django 4.2 none since 2026-04-07, and the public demo ran on them. Now: Python >= 3.11 (3.10's end of life
      was 2026-10-01; CI, NREC and cloud sessions on 3.12), Django 5.2 LTS (fixes to 2028-04-30), DuckDB 2, PyYAML 6,
      setuptools >= 77 (SPDX licence in every package), pyflakes 4.1, htmx 2.0.11, actions/checkout and setup-python
      v7. The ranges are set only in the pyproject.toml files: CI, deploys (update.sh now upgrades the packages) and
      cloud sessions install the newest they allow. The palette cookie moved from `request_started` to a middleware
      (under ASGI, Django 5 sends the signal in another context); the SQL lambdas are written `lambda x: ...`. DuckDB
      2.0.0 gives the same annotate output (golden hash) and the 220-page crawl of the real release finds no errors
- [x] DuckDB 2 (2.0.0 of 2026-10-21): the lambdas, and two tests that left a half-read result on DuckDB's shared
      connection (`fetchall()` instead of `fetchone()`); the product code was already fine
- Moved to step 9 (Push 3): the public pool in every install (I3), Bootstrap and htmx in the package (I1), install
  by tag and the PyPI names (I4), the install on macOS and Windows (I5)

## Step 9: Push 3, industry users (G, 2026-11-04; specs in ROADMAP.md "Push 3")
Phase 1, ready to hand to companies:
- [x] I1 Bootstrap 5.1.3 and htmx 2.0.11 shipped with the package (static/snpportal/vendor/, sha256 in its
      README.txt): no page loads a script or style from elsewhere (tested)
- [x] I2 Data-handling sheet: README "What is stored, and what goes over the network" and its short form on a local
      install's Help page. A draft: the wording is G's to confirm (DECISIONS #30)
- [x] I3 The public pool in every install: `salmo-snp download` and `serve` build it from the release when it is
      missing or stale (snpscore.pool stamp: the rules, snpscore and the sites); NREC's deploy too. Sites: the
      12-fish set until DECISIONS #15
- [x] I4 Versions users can name, the code parts: every export names the installed salmo-snp, snpscore and DuckDB;
      `salmo-snp info` lists them; release.yml checks a tag and attaches constraints.txt; README "install by tag".
      Still G's: the v0.1.0 tag and the PyPI names (DECISIONS #25)
- [x] I5 The install on macOS and Windows: .github/workflows/platforms.yml runs tools/user_install_test.sh there (tags,
      weekly, by hand, and on pull requests that touch packaging); both passed. Which systems to promise: DECISIONS #26
- [ ] I6 G's tier rules (DECISIONS #1-#5), then the genome-wide release v0.1 (step 4)

Phase 2, chip design (Axiom first: DECISIONS #27):
- [x] I7 Saved design projects (local installs): the Design panel saved as versions of a named project in the data
      folder, the diff of two versions, downloads per version, export and import as a zip, a version opened in the
      Design panel again (projects.py)
- [x] I8 Purposes and target sizes: weights.yaml design.presets (genomic selection, parentage and traceability, trait
      panel) set the designer's defaults (Panel tab Purpose links, `lib.cli panel --purpose`); design.target_sizes are
      suggestions for Markers. Every number PROVISIONAL (DECISIONS #31). Mixes: a purpose with a share per purpose
      (`mix:`; lib.panel.mix designs each share in turn, each with its own numbers; selection_and_traits 90/10)
- [x] I9 The user's own population (local installs): a VCF with genotypes or a table of frequencies, counted as it
      streams (af, maf, n, call rate, exact HWE p) and deleted; the Design panel's MAF, the upgrade's QC and the
      design report use it (lib/population.py)
- [x] I10 Probe uniqueness against the Ss4R duplicate: the Design panel's check (lib/uniqueness.py), a Duplicate
      column, counts in the design report. LORe SNPs have close copies on both flanks 3x as often as others (43% vs
      14% of 2,000 SNPs). The threshold that warns is G's (weights.yaml assay.max_paralog_identity, DECISIONS #32). A
      genome-wide seed index was measured and left out: ~11 GB for 2.76 Gb, against a 341 MB release
- [x] I11 Several chips side by side (markers, density, spacing, gaps, functional content, overlap) and 'Upgrade a
      chip' (keep passing markers, drop failing ones by call rate and HWE in your population, fill gaps and add the
      panel's SNPs up to a size); thresholds PROVISIONAL (weights.yaml design.upgrade_*, DECISIONS #31)
- [x] I12 A printable design report per Design panel and per project version (panel_report.py): two A4 pages for the
      known-loci example
- [ ] I13 Vendor round trip with real Axiom files from a partner, then Illumina and KASP
- [x] I14, part: Primer3 input for amplicon and GT-seq panels (the SNP as target, PCR settings PROVISIONAL, amplicon
      overlaps noted) and an Agena MassARRAY file (layout unverified), on the Export tab and the Design panel
- [ ] I14 rest: LD-aware thinning (needs the LD reference, DECISIONS #19: a population upload keeps counts only)

Phase 3, variant scores:
- [x] I15 One layer format for per-variant scores (layers.yaml format variant_scores: score and percentile; shown on
      the Table, card and locus pages; weight 0 until weights.yaml variant_scores names a percentile, DECISIONS #33)
- [ ] I16 ChromBPNet scores (27 conditions; its own repository on Orion, docs/CHROMBPNET.md), then DeepFARM (retrained
      by G) and a CADD-like score, as I15 layers in a release

Phase 4, genomes (later):
- [x] I17 Several releases side by side on a local install: the Releases page switches the release new work uses; a
      job, a Design panel and a saved version keep reading their own; each release's genome is found by its file name
      in the data folder, so assemblies never mix
- [x] I18 Placement by probe sequence: flank_keys.parquet (16 nt either side of every public site, from the genome),
      `snpscore annotate --place-by-flank` and the Design panel's chip upload. In release 2026-11-05: 5,582,506
      unique keys from 7,572,808 sites (1,990,301 sites left out, their key found at another site too), 65 MB, built in
      about 2 min on G's Mac. Every upload is its own acceptance check (2026-11-05): placements checked against the
      genome (whole flank, no mismatch allowed) and the rs IDs (agreement counted, disagreements kept at the flank's
      position and named), misses explained, on the chip card and in the CLI. A real ICSASG_v2 Axiom manifest's
      counts are still to come: none on G's Mac on 2026-11-05 (DECISIONS #34, #36)
- [x] I19 ICSASG_v2 to Ssal_v3.1 for any position: liftover_icsasg_v2.parquet, collinear blocks from EVA's rs IDs on
      both assemblies (735,344 blocks over 1.49 Gb, 5.3 MB; a hold-out of 10% of the rs IDs: 89.5% inside a block,
      99.97% of those to EVA's own position); `snpscore annotate --from-assembly ICSASG_v2`, the Score form's and
      chip upload's 'Positions on'. Needs a release built after PR #3
- [x] I19 Ssal_v3.1 <-> fSalSal1 (GCA_965601325.1, NCBI's RefSeq reference): prep/align_assemblies.py (each chromosome
      against the same fSalSal1 chromosome, minimap2 asm5 through mappy), liftover_fsalsal1.parquet for uploads and
      liftover_to_fsalsal1.parquet for the exports' fSalSal1_chrom/pos columns; fSalSal1 chromosome names (OZ..., NC_...)
      accepted (the code; the alignment and its tables postponed, G 2026-11-06). Chromosome 25 checked (2026-11-06): 94.5% of its public sites convert, the fSalSal1 base is one of the two
      alleles at 99.97% of them, 99.66% come back to the same position. Needs the alignment run before a build
- [ ] I20 A release on the new Atlantic salmon assembly (fSalSal1, NCBI's RefSeq reference): planned as one update
      with every layer made there (G, 2026-12-10; docs/FSALSAL1.md, DECISIONS #87-#93); held for the next big
      release (G, 2026-12-11)

## Portal roadmap v2 (full specs in [ROADMAP.md](ROADMAP.md))

First push = waves A-C (items marked **now**), then wave D (GWAS, M7). Ticked when built and tested.

### M1 Foundations: safe, traceable, testable, consistent
- [x] P1.1 Sanitise user columns and sandbox DuckDB (confirmed SQL-injection path) (S, must, **now**)
- [x] P1.2 Remote bigWig/BGZF reader core: one read per tree node, keep-alive, deadline (M, must, **now**)
- [x] P1.3 Job folders, background annotation, precomputed tiers with tier_terms, jobs from rows (M, must, **now**)
- [x] P1.4 Release pinning, weights snapshot, provenance headers and methods text (M, must, **now**)
- [x] P1.5 Design system (minimal): palette, partials, stylesheet, accessibility (S, must, **now**)
- [x] P1.6a Offline test kit: synthetic bigWig writer, range server, golden hash, test markers (S, must, **now**)
- [x] P1.6b Synthetic GWAS generator (make_synthetic.py gwas): Wave D (S, must)
- [x] P1.7 Extend the fixture to all known loci (S, should)

### M2 Trustworthy upload
- [x] P2.1 Chromosome aliases, validation report and assembly/strand check (M, must, **now**)
- [x] P2.2 Upload page redesign with examples, paste box and safe limits (S, must, **now**)
- [x] P2.3 Privacy and data-lifecycle hardening (S, must, **now**)
- [ ] P2.4 Optional in-browser genotype stripping before upload (S, should)
- [x] P2.5 ICSASG_v2 -> Ssal_v3.1 offline position table (L, should): I19, from EVA's rs IDs
- [x] P2.6 Chip manifests, PLINK files and header aliases (S, should, **now**)

### M3 Results overview and table
- [x] P3.1 Public background pool and background summary (S, must, **now**) (1.6M public sites in 30 s)
- [x] P3.2 Overview dashboard (server-rendered SVG, linked to the table) (M, must, **now**)
- [x] P3.3 Results table that scans quickly (M, must, **now**)
- [ ] P3.4 Custom condition presets and preset comparison matrix (S, should)
- [x] P3.5 One-page report (print to PDF) (S, should)
- [ ] P3.6 Tissue-pattern UpSet plot (M, could)

### M4 Locus browser and evidence card with salmobase tracks
- [x] P4.1 Track registry (tracks.yaml) from the AQUA-FAANG trackhubs (S, must, **now**)
- [x] P4.2 Gene-model features layer and gene descriptions (S, must, **now**)
- [x] P4.3a Server-rendered SVG locus browser: local annotation lanes (no network) (M, must, **now**)
- [x] P4.3b Live AQUA-FAANG ATAC signal lanes from salmobase (M, must, **now**) (live salmobase ATAC: 1.4 s cold, 0.1 s warm)
- [x] P4.3c Per-condition ChromHMM lanes (genome-wide segmentation) and ChIP/RNA rows (M, should) (ChromHMM toggle + H3K27ac/H3K4me3 rows; RNA rows not shown)
- [x] P4.4a Evidence card core and permanent variant page (M, must, **now**)
- [x] P4.5 Coding consequence (VEP-lite) from the canonical CDS and the genome (M, should) (weights.synonymous PROVISIONAL = coding)
- [x] P4.6 molQTL evidence contract (minimal, synthetic until nf-rasqual tables arrive) (S, could) (real public tables instead: R4)
- [ ] P4.7 Condition x assay signal matrix at the SNP (M, should)
- [ ] P4.8 Genome-wide ChromHMM state layer (not only inside robust peaks) (M, should)
- [ ] P4.9 Build-time per-peak signal layer (M, should)
- [ ] P4.10 Per-base GERP RS lane and value (S, could)
- [ ] P4.11 Allele-specific accessibility in AQUA-FAANG fish (L, could)
- [ ] P4.12 Rainbow trout functional conservation (L, could)
- [ ] P4.13 Gill ATAC peak display layer (sea lice, AGD) (S, should)

### M5 Explore without an upload
- [x] P5.1 Landing page with one search box and resolver (S, must, **now**)
- [x] P5.2 Gene page, and gene or interval lists to candidate jobs (M, must, **now**)
- [x] P5.3 Known-loci catalogue with effect alleles (S, should, **now**)
- [x] P5.4 Data, methods, glossary, help and 'Run it locally' pages generated from the release (S, must, **now**)
- [ ] P5.5 Element pages and element tissue specificity (M, should)
- [ ] P5.6 Candidate target genes beyond the nearest gene (M, should)
- [ ] P5.7 Gene expression per tissue x condition with tau (M, should)
- [ ] P5.8 Ss4R ohnolog context (S, should) (ss4r layer from the AQUA-FAANG salmon-trout table, Known loci column and gene page links done; mirrored expression bars to do)
- [x] P5.9 TF motif disruption (ref vs alt) (M, should) (built 2026-10-19: 'More public data' below)
- [x] P5.10 Ortholog names for unnamed salmon genes (S, should, **now**)
- [x] P5.11 Guided 'vgll3 and maturation' tour (S, should, **now**)
- [x] P5.12 rsID support (S, could) (EVA rs bridge: R6)

### M6 Breeding toolkit: assayable markers, panels, chip comparison and exports
- [x] P6.1 Public allele frequency 'point' layer and peak ids (Wave A) (S, must, **now**)
- [x] P6.2 Assay designability QC from the Ssal_v3.1 genome (M, must, **now**) (thresholds provisional; revisited in push 2)
- [x] P6.3 Panel designer (backbone + functional fill under constraints) (M, must, **now**)
- [x] P6.4 Vendor submission exports (Illumina-style, Axiom-style, KASP) and the zip bundle (M, must, **now**)
- [x] P6.5 Genomic-prediction priors bundle (BayesRC, GFBLUP/MultiBLUP, LDAK, annot) (S, must) (`--format priors`; portal: default categories under 'More formats', no category checkboxes yet)
- [x] P6.6 Compare with an existing chip (overlap, gaps, new functional coverage) (S, should, **now**)
- [ ] P6.7 Saved, versioned panels with diff (opt-in retention) (M, could): now I7, kept locally
- [ ] P6.8 Ohnolog cross-hybridisation risk for probes (L, could): now I10
- [x] P6.9 Genetic map (cM) layer and cM-based spacing (M, should) (Brekke 2023: R5)
- [ ] P6.10 Multi-population allele frequencies (M, could): the user's own populations are I9

### M7 GWAS summary statistics and functional fine-mapping (Wave D)
- [x] P7.1 Sumstats upload mode with format detection and harmonisation (M, must)
- [x] P7.2 Manhattan plot, tier-stratified QQ plot and loci table (M, must)
- [x] P7.3 LocusZoom-style regional association plot on the locus browser (S, must)
- [x] P7.4 Wakefield ABF fine-mapping with uniform vs functional priors (M, must) (synthetic GWAS; planted vgll3 Met54Thr rises under the functional prior)
- [x] The GWAS results' tabs (G, 2026-11-29: "update the gwas association page to match the style and setup of the overview
      tab ... remove the overview tab ... Have a locus tab, that shows the locus viewer"): Association (the summary in one
      row above the Manhattan plot, the loci with a Settings menu, More charts and Upload check as fold rows), Locus (a
      button per locus, its regional plot and credible set), Table, Export
- [ ] P7.5 Enrichment vs matched background and 21-condition relevance heatmap (M, should)
- [ ] P7.6 Public LD reference from the 504-fish phased panel (L, should): also for I14's LD-aware thinning
- [ ] P7.7 Functional proxy finder for array lead SNPs (M, should)
- [ ] P7.8 Colocalisation with caQTL/eQTL and between two traits (L, should)
- [ ] P7.9 Heritability enrichment helper (S, could)

### M8 Scale, API and going-online readiness
- [x] P8.1 Speed up annotate (nearest gene by ASOF joins, narrow table) (M, should) (nearest gene 79.5 s -> 2.1 s on 1.6M SNPs)
- [ ] P8.2 Versioned JSON API v1 (M, should)
- [ ] P8.3 Offline CLI parity for confidential data (M, should)
- [x] P8.4 Health endpoint (/snp/health/, no content) and a test that no log line holds a coordinate; Server-Timing
      headers and counters not done
- [x] P8.5 `snpscore verify`, `snpscore diff`, and a Django system check (a damaged release fails `manage.py check`)
- [ ] P8.6 Fair-use limits and queue fairness (S, could)
- [ ] P8.7 Genome-wide annotated public catalogue and per-category downloads (M, could)
- [ ] P8.8 Remote reader extras deferred from P1.2 (S, should)

### Push 2: research-driven (specs in RESEARCH.md)
- [x] R1 Public AF from the 504-fish panel (not the 12-fish INFO AF); relabel the population; keep frequencies only (S, must)
- [x] R2 Vendor export corrections: sidecar provenance, numeric build, uppercase IUPAC, TOP/BOT 'cannot determine', locus names, chr 0, flank lengths, panel bin/spacing warnings; TOP/BOT oracle test (S, must)
- [x] R3 Known-loci catalogue 6 -> 36 verified rows across 8 traits; published-associations lane and card callout; bco1l A (+) = red (S, must)
- [x] R4 Real molQTL lead-SNP layer from the public nf-RASQUAL tables (brain, gonad, liver, muscle ATAC + 5 RNA; weight 0; licence to confirm) (M, should)
- [x] R5 Genetic map layer (Brekke 2023, native Ssal_v3.1, male/female cM) and cM spacing in the panel designer (S, should)
- [x] R6 rsID search and ICSASG_v2 -> Ssal_v3.1 for known variants via the EVA release 9 rs bridge (S, should)
- [x] R7 Alias table: accept .2 GenBank versions (chr 9, 11, 18, 26); warn on HG993277.1 (S, should)
- [x] R8 AQUA-FAANG itemRgb palette option, citation block, ENA/FAANG metadata on the Data page; SalmoBase gene deep links; NCBI LOC search (S, should)
- [x] R9 P4.5 note: vgll3 Met54Thr is T46M on ENSSSAT00000230965 (offset 8 to the published numbering) (S, could)

### Simplification pass (plan in [SIMPLIFY.md](SIMPLIFY.md); cuts are reversible from git)
- [x] S1 One caveat line per page (synthetic prefix), qualifiers next to numbers, no per-figure provenance captions, slim footer
- [x] S2 Overview: top-10 SNPs first, 4 tiles, 3 open figures; the rest behind one click
- [x] S3 Table: one row of filters + 'More filters', default columns, drawer
- [x] S4 Panel and Export: panel first, 1 figure, 25 rows; whole-list downloads only on Export
- [x] S5 Association and regional plot: Manhattan and loci first, settings under 'Advanced settings', QC as one line
- [x] S6 Evidence card and variant page: tier and why first, word budget
- [x] S7 Score, GWAS page and landing: one trait select, one primary action, short search help
- [x] S8 Gene and known loci pages: word budgets, 10/25-row lists
- [x] S9 Help, Methods, Data, Tour (5 steps) and Report: definitions in one place

### Results refresh (to 2026-10-11)
- [x] Tiers count all 21 conditions everywhere (no Active in); the Table filters on its columns (Chromatin: a peak or an active state in the picked conditions, a filter only) and takes single SNPs out with +/-
- [x] Evidence card in the Table's drawer: score blocks against the tier cut-offs, a mini locus browser (+-10 kb) with chromatin tiles, the marker section; 'Open locus browser' widens the drawer over the page
- [x] Score page lists this browser's results; Design panel page (Add to panel from the Table, chip comparison, problems-first SNP list with drops by hand, vendor files; this browser only, 24 h)
- [x] Guided tour (8 slides, new screenshots), Help, Methods, Run locally, report, READMEs and methods text match the above

### More public data (2026-10-19/20)
- [x] Synchrosmolt parents' allele frequencies (`synchrosmolt_af`, ENA PRJEB114348; 108 WGS fish) and the locus browser's Public SNPs group (combined row, a row per dataset)
- [x] (G, 2026-11-24) The parents' whole-genome set instead (112 fish, 3,993,949 SNPs; not online: layers.yaml `local`), from the next release
- [x] TF motif evidence: JASPAR 2024 motif changes at SNPs in robust peaks (+1, G's rule), the card's TF motifs section (logos, both alleles' scores) and the browser's TF motifs group
- [x] Known loci: the three chromosome 14 hubsmolt SNPs (Saitou et al. 2025 preprint, Fig. 4)
- [x] Public demo at https://158.39.75.9/snp/ (deploy/nrec.sh with the IP and the sslip.io name)
- [ ] CGD Axiom array positions (ENA PRJEB107807): need Ssal_v3.1 positions from the submitters (README "Not added")
- [ ] Synchrosmolt gill eQTL table (45,543 SNP-gene pairs): ask the Sandve lab; would join the molQTL lane
- [ ] DeepFARM salmon scores: ask D. T. Nguyen for the model weights or precomputed scores for the 504-panel SNPs (now I16)
- [ ] LD reference (Synchrosmolt parents or the 504-fish panel, r2 pairs only): G to choose the population
- [ ] Motif hits in repeats (low-complexity motifs such as EWSR1-FLI1 and ZSCAN4 fire most): G to decide whether to skip soft-masked windows

### Review pass (2026-10-07)
- [x] Six-lens review (correctness, security/privacy, Python 3.8 + performance, UI/UX, science, tests/docs): 49 findings, 48 confirmed by two skeptics, fixed (commits e246d89 / 59c27b0)
- [x] Final check: snpscore 100 + portal 57 tests, dev and live suites, 953-URL smoke test on release/dev
- [x] Cross-package leftovers (chip cap, trait SD check, spill dirs, allele note, MAF bins, demo script, GWAS methods text, export panel list) (commits 5abd2a2 / b5ed092)

### Review 2026-11-04 (cloud session; what is still to do is in step 8)
- [x] Real release 2026-11-03 through `salmo-snp serve` in the cloud: the four examples and a pasted list scored, then
      220 pages crawled with their links and every export of each job: no server errors (the 400s are the 50,000-SNP
      vendor-file cap, whose message pointed to the unlinked Panel tab: fixed)
- [x] A new user's install (tools/user_install_test.sh) on Python 3.13 and 3.14 (Django 4.2.30, DuckDB 1.5.6): passes
- [x] Django 5.2.19 + DuckDB 1.5.6 on Python 3.12: one test fails (step 8); Django's system check is clean
- [x] tools/check.sh runs what CI runs, and CI calls it; pyflakes now covers the Django app too (one unused variable
      removed); the leftover 'AGENT' build comments are gone
- [x] Cloud sessions on CI's Python and versions (tools/cloud_setup.sh, uv's Python 3.8); get_data.sh over REST;
      user_install_test.sh no longer leaves build/ folders in the source tree
- [x] `salmo-snp serve` says when the release this version expects isn't downloaded
- [x] Docs: README rewritten as the user guide; stale names and paths fixed in the folder READMEs and AGENTS.md files
      (snpportal.lib, src/snpdata/build.py, dated release folders, AGENTS.md for CLAUDE.md); status notes on ROADMAP,
      RESEARCH and SIMPLIFY; DECISIONS #22-#26 brought up to date; this tracker's Next

### Manual QA (not automatable)
- [x] Evidence card prints on one A4 page; report on two (49 cards and 5 reports, headless Chrome A4; not Safari/Firefox print)
- [x] Locus browser readable at 1280 px and on a tablet (768/1024/1280 px in headless Chrome; below 992 px wide figures scroll in their card; no real tablet)
- [x] Colour-blind check of tier and ChromHMM palettes (Machado 2009 simulation, CIEDE2000; 'Ensembl regulatory' moved to sky blue; AQUA-FAANG palette's Bivalent vs Repressed_polycomb is close under deuteranopia: labels on cells, tooltips only on lanes)
