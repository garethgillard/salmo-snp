# snpportal

The salmo-snp web portal (a Django app, linked from salmobase.org): score a SNP list against AQUA-FAANG functional maps and tier it by its evidence in all 27
sample conditions, then explore the result (overview, a table filtered on its columns, an evidence card per SNP in the
table's drawer), collect selections in a Design panel, compare it with an existing chip, export it (TSV, Parquet, BED, Illumina-, Axiom- and KASP-style files, genomic-prediction priors, or a zip bundle) and
print a one-page report.
GWAS summary statistics get Association and Locus tabs in place of the Overview (the summary, Manhattan, loci,
tier-stratified QQ and fine-mapping with a functional prior; a regional plot per locus). Without a list: search (genes, NCBI LOC symbols, rs IDs, positions), gene pages, a locus
browser with live salmobase signal, published associations and molQTL leads, the known-loci catalogue (39 published SNPs
and a gene region across 8 traits, with evidence badges) and a guided tour (an illustrated slide show). Scoring lives in
[snpscore/](../snpscore) and the release it reads is built by [snpdata/](../snpdata) (same repository); this app handles
upload, jobs, display and export, with its plain-Python parts in `snpportal/lib/`.

## Run locally

As users run it (the root README's guide; `snpportal/serve.py`): `pip install "git+https://github.com/garethgillard/salmo-snp"`
(the repository's root: one package, salmo-snp, with this folder's packages and snpscore; G, 2026-11-29), `salmo-snp download` (the release and genome from salmobase, serve.py `DATA_URL`, or a copy
with `--from <folder>`, checked against SHA256SUMS and the manifest, into the platform data folder) and `salmo-snp
serve` (http://127.0.0.1:8000/snp/, this computer only). serve sets `SNPPORTAL_LOCAL`: results are never expired (`jobs.keep_seconds()` is None, cleanup deletes nothing) and the
Score, Help, Design panel and Run locally pages say the results stay on this computer. `salmo-snp serve --release
<folder>` uses a release built with snpdata. For development with the published data, `bash ../tools/get_data.sh`
and `salmo-snp serve` are enough; to build the release yourself (it needs ~1.5 GB of public inputs):

```bash
conda env create -f ../environment.yml && conda activate salmo-snp   # Python 3.12 and the three folders, editable
cd ../snpdata
snpdata fetch                                         # the public inputs, into data/raw
bash prep/make_demo.sh                                # the examples (layers.yaml 'demo'): 50K public sites, the
                                                      # SYNTHETIC demo chip and the SYNTHETIC maturation GWAS
snpdata build --out release/dev                       # copies the examples that exist into release/dev/demo/
snpscore pool --release release/dev --background data/raw/12_samples_genotype_filtered_on_504.vcf.gz
cd ../snpportal
python manage.py runserver                            # http://127.0.0.1:8000/snp/
python -m pytest -q tests                             # snpportal.lib
SNPPORTAL_WORKERS=0 python manage.py test snpportal   # the pages; builds a release from snpdata/tests/fixture
```

`snpdata build` copies only the examples that exist, so run it again after making them. To try the portal, use the
Examples on the Score page, which is the home page `/snp/` (the release's `demo/` inputs: known loci, the SYNTHETIC demo chip and the
SYNTHETIC maturation GWAS; `example=public_50k` still works but is not offered), paste a few positions or rs IDs, upload
`../snpdata/tests/fixture/snps.vcf`, or follow the guided tour (`/snp/tour/`). The Score page's tabs (Upload SNPs,
Paste positions, Genes or regions, Structural variants, GWAS) open with `?input=file|paste|regions|sv|gwas` (or
`#gwas`); the Known SVs and SVs (synthetic) examples post `kind=sv`. On the Design panel,
'Use the demo chip' compares the panel with the SYNTHETIC demo chip.
`python manage.py tour_images [--base http://localhost:8000/snp/] [--only SLUG ...]` retakes the tour's screenshots
(`static/snpportal/tour/`; with `--only`, those slides', the others keeping theirs) from a running portal with headless
Chrome (`--chrome` or `CHROME` if it is not in the usual place; as root, a wrapper that adds `--no-sandbox`), in one
fresh profile: it scores the examples, adds the known loci to that profile's Design panel with the demo chip, and writes
`tour.css` with each callout's box. Retake them after changing a page the tour shows; `tests_tour` checks every slide has
its image and boxes.

The tab and the Table's filters live in the URL, so a view can be bookmarked or shared; the download follows them.
`SNPPORTAL_TEST_RELEASE=<folder>` makes the tests reuse (a copy of) a release already built from the fixture.
`SNPSCORE_DEV=1` adds a load check: the 1.6M-site public VCF scored on the background pool against release/dev
(about 85 s here; the POST returns at once).

`snpsite/` is the minimal Django project around the app (development, `salmo-snp serve` and the NREC demo). Its `templates/salmobase/base.html` stands in for
salmobase's real base template. It serves static files while `DEBUG` is on.

## Public demo (NREC)

The demo runs at **https://158.39.75.9/snp/** (also https://158-39-75-9.sslip.io/snp/); redeploy with
`bash deploy/nrec.sh nrec 158.39.75.9 158-39-75-9.sslip.io`. Until 2026-10-28 it was at 158.39.200.140, before the
VM lost its network port and got a new address.

`bash deploy/nrec.sh <ssh host> <web name> [<web name> ...]` sets up an NREC VM (GOLD Ubuntu 24.04 on the `dualStack`
network, so it has a public IPv4 address; ports 22, 80 and 443 open). The code on the VM is a clone of this repository
(`/srv/snpportal/salmo-snp`, read with a read-only deploy key the script makes and registers with `gh`); from this Mac
it copies the release serve.py `RELEASE` names (`snpdata/release/<RELEASE>`) with its public pool, which it builds
here with `snpscore pool` (on DuckDB 2 the VM's 2 GB RAM can't), and the genome to `/srv/snpportal`. On the VM it installs the packages (the newest Django,
DuckDB and gunicorn they allow; every deploy upgrades them) in a venv, Caddy for HTTPS (a site per name: an IPv4 address gets Let's Encrypt's short-lived IP certificate,
renewed by Caddy; a `<ip-with-dashes>.sslip.io` name works too) and systemd units for the app (`snpportal`) and an
hourly `snpportal_cleanup`. Rerun it for a new release or new web names: results and the secret key are kept. The
snpsite project serves the demo with `DJANGO_DEBUG=0` and the settings in `/srv/snpportal/env`; `SNPSCORE_GENOME`
points snpscore at the VM's genome copy. Logs: `journalctl -u snpportal`. salmo-cells' demo shares the VM
(https://158-39-75-9.sslip.io/cells/; its own `cellportal/deploy/nrec.sh` installs it): when `/etc/caddy/salmo-cells.caddy`
exists, each site this script writes imports it, so a rerun keeps the `/cells/` routes.

### Deploying the demo

The demo is updated only when G decides (G, 2026-11-06): a batch of merged, tested changes at a time, not every merge.
Run the `deploy` workflow on `main` (Actions > deploy > Run workflow, or `gh workflow run deploy.yml --ref main`): it
runs the tests (`.github/workflows/tests.yml`), then connects to the VM and runs `deploy/update.sh` with the tested
commit. Pushes and merges to `main` run the tests only. The script checks it out, reinstalls snpscore, collects static
files and restarts the portal; if the portal doesn't answer within 40 s it goes back to the previous commit and the
job fails (Actions tab), as it does after 15 minutes. The key GitHub uses can run nothing else on the VM (a forced
command in `authorized_keys`). One-time setup, after `nrec.sh`: `bash deploy/github_deploy.sh nrec 158.39.75.9` (makes
that key, stores it as the repository secret `NREC_DEPLOY_KEY` with the host key, and sets the variable `NREC_HOST`;
rerun it to replace the key). Releases are not in git: they are built on Orion and published on salmobase (docs/ORION.md), and after a deploy `deploy/species.sh` installs a release that serve.py names and the VM lacks from there, with the pool published beside it (a salmon release becomes /srv/snpportal/release). The same script then removes from /srv/snpportal/releases/ a release the code no longer names, once no job, Design panel or saved project kept on the server was made with it (G, 2026-11-25; `deploy/species.sh cleanup` runs only that). The `species-data` workflow (a build on GitHub's runner, sent to the VM) and `nrec.sh` still work. The public pool
after a change to weights.yaml or snpscore: species.sh replaces a named release's stale pool with the one published
beside the release on salmobase (`releases/<version>/pool/`) when that was made for the deployed release, weights and
snpscore and has all its sites (G, 2026-12-08: the Orion chat rebuilds and publishes them, docs/ORION.md "A pool
after a change to the rules"), a download of a minute or two. Only a pool still stale after that is the workflow's: the VM (2 GB RAM) can't build it (it swapped for 17
minutes until the SSH session dropped, 2026-11-06), so update.sh says it is stale, and the job then builds it on
GitHub's runner (the release and its genome from salmobase through `tools/get_data.sh`, whose `salmo-snp download`
builds it with the sequence step, so it carries coding consequences) and sends it with the same key (`update.sh pool [version]`, a .tar.gz on stdin), which installs it
only if it fits the deployed release, weights and snpscore. That takes about 40 minutes a species (on 2026-12-08 the
runner got salmon's release and genome from salmobase at under 1 MB/s: 31 minutes, then 5 to build the pool), so the
job may run for 120. This covers every species' release on the VM: update.sh names each release whose pool is still
stale, and the job builds each from its release on salmobase.

From the Docker image (G, 2026-11-26: "set up the deploy to NREC to copy now the docker image to set up there, and
to copy the release from salmobase"): run the workflow with the input `image` set to `latest` or a version. update.sh
then loads the image published in salmobase's datafiles (`docker/latest.json`, checked against its sha256), moves the
checkout to the tag `v<version>` so that species.sh fetches that version's releases from salmobase, and runs the
container in the place of the checkout's gunicorn on 127.0.0.1:8000, with the VM's folders and settings (Caddy is
unchanged; results stay). The container never builds a pool there (`SNPPORTAL_POOL_BUILD=0`); stale ones come from the
workflow as before, now built with the genome so that they carry coding consequences. If it does not answer, the
checkout's portal takes the port back and the job fails; a run without the input (a commit) goes back to the checkout's
portal. It needs Docker on the VM, once: `DOCKER=1 bash deploy/nrec.sh nrec 158.39.75.9 158-39-75-9.sslip.io` from G's
Mac, and a published image (a vX.Y.Z tag; then `deploy/publish_image.sh` on Orion). Until the first image deploy passes
its smoke test, the checkout's deploy stays the default.

update.sh runs the steps of the commit it has just checked out (packages, releases, static files, restart), so a
change to them takes effect in the deploy that brings it (tests/test_deploy.py). Until 2026-11-25 a deploy ran the
update.sh already on the VM and such a change arrived one deploy late: the `chrombpnet` extra (numpy and onnxruntime,
for the card's Predict button) took two deploys that day. species.sh fetches only what changed: a file that a
release on the VM holds with the same sha256 is copied from it (most layers, from one release to the next), and a
genome file with the manifest's sha256 is kept.

## On the salmobase server

The live installation (being prepared: G, 2026-11-25) is an address of salmobase, `/snp/`, not merged into its
Django. [../docs/SALMOBASE.md](../docs/SALMOBASE.md) is the brief for installing and updating it there, with the
commands; in short:

- salmobase runs as a Docker Compose project with Apache inside its `app` container (its repository:
  https://gitlab.com/elixir-nmbu/salmobase). The portal is a container of its own in a compose project of its own
  (`deploy/compose.salmobase.yml`) on salmobase's network, named `snp`; one block in salmobase's Apache file sends
  `/snp` to it, as that file already sends `/docs` to salmobase's docs container (`deploy/salmobase-snp.patch` is
  that change, for a merge request to salmobase's repository).
- `deploy/server.sh` starts it (in the image of `deploy/Dockerfile`, or from a virtual environment on a server
  without Docker): the secret key, a look at each species' release (`manage.py snpportal_prepare`), Django's checks,
  an hourly cleanup, gunicorn. gunicorn serves everything under `/snp/`, static files included
  (`DJANGO_STATIC_URL=/snp/static/`, `SNPPORTAL_SERVE_STATIC=1`); results are kept 30 days (`SNPPORTAL_KEEP_HOURS`, 720).
- `SNPSCORE_SALMOBASE` names the server's datafiles folder (what `https://salmobase.org/datafiles/` serves; the
  image sets it to `/datafiles`, where the compose file mounts that folder read only). The portal then reads where
  they are published: the releases (`datasets/salmo-snp/releases/`; the default is the release this version names,
  and each species' named one for new work), the genomes, the AQUA-FAANG tracks and the models' files
  (`snpscore.bbi.local` maps an address under salmobase's datafiles to the file). A file that is not there is read
  from its address. Without the setting, `SNPSCORE_RELEASE` and `SNPSCORE_GENOME_DIR` name a release folder and the
  genomes, as on the NREC demo.
- `SNPPORTAL_DATA` (`/data` in the container) holds results, the secret key and, outside a container, the static
  files. Nothing else is written. The container runs as any user (`user:` in the compose file), so the data folder
  needs no special owner.
- Beside salmobase's own Django on the same host name: the portal's cookies have names of their own
  (`snpportal_csrftoken`, not Django's usual `csrftoken`) and, with `SNPPORTAL_COOKIE_PATH=/snp/` (server.sh sets
  it), are sent to its own pages only; its pages may be framed by its own pages alone (the Table's drawer frames the
  Locus browser), and a result's page says `noindex`.
- The public pool is read from the release's `pool/`. A release folder the portal may write to gets its pool built
  at the start; a published folder is read only, and its pools are built on Orion and published with the release.
- `deploy/survey.sh` reads what a server offers (it changes nothing); `../tools/smoke.sh <address>` tests a running
  portal: its health page, and every example of each species scored through the job queue.

Tried in a cloud session on 2026-11-25, nothing on the server itself: the container on a mock of the server's
datafiles folder made from releases 2026-11-25 and trout-2026-11-25 (read only), in its own compose project on the
network of a stand-in for salmobase's (salmobase's real Apache file with the block, a Django with a form of its
own). The smoke test and an upload passed through that Apache, each site's forms worked with the other's cookies in
the same browser, a prediction ran from the model files in place, the portal's container was replaced without a
restart of Apache, and nothing in the datafiles folder changed.

## How it works

Every upload, pasted list, example or candidate list is a **job**: a folder `results/<uuid>/` (mode 0700, files 0600)
annotated by a small thread pool (`jobs.py`). The upload streams straight into the results dir (never memory or the
system temp dir), and the POST redirects to the results URL, which shows a progress panel that htmx polls every second.
The folder holds:

| File | What |
| --- | --- |
| `job.json` | state (queued/running/done/failed), stage, n_rows, heartbeat, timings, error_code, input kind/format/sha256, release, manifest and weights sha256, snpscore and DuckDB versions, created_utc, preset (written atomically) |
| `input.<ext>` | the uploaded list, deleted as soon as annotation ends |
| `result.parquet` | `snpscore.annotate` output |
| `tiers.parquet` | `file_row_number` + `tier__<preset>`, `tier_score__<preset>`, `tier_evidence__<preset>`, `tier_terms__<preset>` for every preset, so switching presets never rescores |
| `summary.json` | everything the overview draws (tiers, bins, conditions, regions, terms, MAF, assay status and reasons, known-locus and molQTL counts, gaps per preset): see `jobs.summarise` |
| `validation.json`, `rejects.tsv` | snpscore's upload QC and dropped rows (shown on the results page; rejects downloadable) |
| `weights.yaml`, `manifest.json` | snapshot of the release: editing the release never changes an existing job, and a banner says when it changed |
| `panels/<hash>.parquet`, `.json` | each panel designed on the (unlinked) Panel tab (folder 0700): the result columns plus `source_row`, `selection_reason`, `panel_rank`, `design_score` (and the chip columns); the .json holds hash, preset, params, summary, chip label. hash = `snpportal.lib.panel.params_hash` of the preset, parameters, weights sha256 and chip sha256, so the same URL gives the same file |
| `chip.parquet`, `chip.json` | the reference chip of the (unlinked) Panel tab (chrom, pos, id), and its label, SYNTHETIC flag, kept/rejected rows, sha256, density per Mb and the comparison per preset |
| `chip_rows_<sha>.parquet` | `file_row_number`, `on_chip`, `dist_to_chip`, `near_chip` of every SNP for that chip (`results.chip_view`, made once from chrom and pos); pages that use the chip columns join it by row number (`novel_functional` = tier 1-2 and not near the chip) |
| `sumstats.parquet`, `gwas.parquet`, `gwas.json` | GWAS jobs (`input_kind` gwas): the summary statistics as read, harmonised to Ssal_v3.1, and the upload QC report (see snpscore README "GWAS") |
| `loci/<hash>.json`, `.parquet` | GWAS jobs: the loci (the `association.MAX_LOCI` = 200 strongest, and how many there are) and the fine-mapping table of one trait and settings; hash = `params_hash` of the trait and settings, so each page reads them instead of clumping again |

A job whose heartbeat is older than 5 minutes (server restarted) is marked failed; more than 10 queued jobs give 503.
`jobs.create_from_rows(rows, label)` makes a job from `(chrom, pos, id, ref, alt)` tuples (gene and interval lists). `job.json` `input_kind` is `snps`, `gwas`, `from_rows` or `sv`.
SV jobs (structural variants, from the Structural variants tab, its paste box through `jobs.parse_sv_paste` and
`create_from_sv_rows`, or the SV examples) are annotated by `snpscore.annotate_svs`; their result has `end` and
`length` (`results.is_sv`), which the Table (the SV's span, a Size column, location and track filters by overlap), the
card (the SV as a band in the mini browser, its overlapped peaks outlined, what it overlaps under Details), the locus
browser (SVs as bars over their span) and the exports (BED over the span) use. SV jobs have no panels, vendor files,
priors or public-SNP comparison; their pages say SVs where SNP pages say SNPs (`jobs.sv_wording`, in the middleware).

Pages (under `/snp/`; view state lives in whitelisted URL parameters, so every view can be bookmarked):

| URL | What |
| --- | --- |
| `results/<key>/?tab=overview\|table\|export` | the results tabs: see "Results tabs" below |
| `results/<key>/?tab=panel&design=1&n=&spacing_kb=&spacing_cm=&cm_map=&backbone=&maf=&per_gene=&per_element=&assay=&exclude=&gap_mb=` | panel designer as a link (blank or invalid values fall back to weights.yaml `design`; `spacing_cm` and `cm_map` (mean, female, male) only with the `cm` columns) |
| `results/<key>/panel/` (POST) | the designer's form, the same fields plus `must` (must-include ids, which never go in a URL): designs the panel and redirects to `?tab=panel&panel=<hash>`, which shows a saved panel with its parameters (for another trait: the same parameters) |
| `results/<key>/chip/` (POST) | `chip` file, `demo=1` or `remove=1` |
| `results/<key>/download/?format=tsv\|parquet\|bed\|illumina\|axiom\|kasp\|bundle\|priors&scope=all\|filtered\|panel-<hash>` | exports with provenance (`&plain=1` drops it, `&include_failed=1` keeps assay failures in vendor files); vendor files hold no comment lines, so `format=<vendor>.provenance` and `.lookup` give their sidecars; `format=rejects` gives the dropped rows |
| `panel/`, `panel/change/` (POST), `panel/download/?format=tsv\|kasp\|illumina\|axiom[&scope=new]`, `results/<key>/add-to-panel/` (POST) | the Design panel: see "Design panel" below |
| `current/` | the results this browser last opened (a cookie), else the Score page |
| `` (the home page) | the Score page: 'Your results' (a green box, only when there are any), the examples and one tab per input, each with the same hint line and Score button; beside them the tour (a screenshot of a SNP's card); it sends `no-store` when it lists results. Delete and Clear panel ask in a small dialog (`data-confirm` on the form, portal.js). 'Your results': the results this browser opened (an HttpOnly cookie, newest first; named by the uploaded file, or 'Pasted' and the time), each with its SNPs, time, a link and Delete (`results/<key>/delete/` with `next=score` comes back here) |
| `results/<key>/report/?[filters][&panel=<hash>]` | one-page printable report (two A4 pages): the Overview's numbers and the top 20 SNPs of the Table's selection, tiers for all 27 conditions |
| `results/<key>/figure/<name>.svg`, `results/<key>/tools/<name>.svg` | Overview and (unlinked) Panel-tab figures (`&format=tsv` for their data) |
| `results/<key>/?tab=association\|locus` | GWAS jobs' tabs (G, 2026-11-29; no Overview): Association (the summary in one row above the Manhattan plot, the loci with a Settings menu, then More charts and Upload check), Locus (a button per locus, its regional plot and credible set) |
| `results/<key>/association/` (+ `<name>.svg`, `download/`, `region/?download=1`) | GWAS figures and downloads; `association/` and `region/` without `download` redirect to the tabs |
| `results/<key>/snp/<row>/`, `variant/<chrom>-<pos>[-ref-alt]/`, `locus/?r=[&key=]`, `gene/<id>/` | a job's SNP (opens its card in the Table's drawer, `?snp=`), variant page, locus browser (with a GWAS job's key it draws the association lane; `&embed=1`: without the site's chrome and with no Back steps, as the card drawer shows it), gene page |
| `tour/?slide=N` | the guided tour: 8 slides in the order of an analysis (Score, overview, Table, card, locus browser, Design panel, GWAS, browse and help; G, 2026-12-01), each a card with a screenshot and numbered callouts, between two large arrows; a click on the slide's right half goes on, on its left half back, and the arrow keys and dots work too (the last arrow is 'Start scoring', and 'Back to Score' sits by the dots) |
| `gwas/` (POST), `candidates/`, `known-loci/`, `search/` | the other pages |
| `help/`, `help/files/`, `help/scores/`, `help/weights/`, `help/data/`, `help/run-locally/` | Help (G, 2026-11-28: the About pages folded in), each page with the contents box (`about.HELP_PAGES`, `_help.html`): Getting started (quick start, the words used and the glossary, the colour key, privacy), Files and search (input formats, positions and names, search, exports), How scores are made (the rules from weights.yaml, reading a score, fine-mapping, every setting), Why these weights (`scoring.py`: the literature and our tests), Data and citing (layers, samples, the Locus browser's tracks, predicted allele effects, how to cite, the methods text for a paper), Run it locally (the `--trait all` command, as the portal's tiers). `about/data/`, `about/methods/`, `about/scoring/` and `run-locally/` redirect to them |
| `colours/?name=portal\|aquafaang` | the locus browser's chromatin-colour toggle (Display options): sets the `snpportal_palette` cookie, back to the (same-site) referring page |

### Results tabs

- Overview, Table and Export; GWAS jobs have Association, Overview, Table and Export, and every link of theirs keeps
  the fine-mapping settings (`sig`, `sugg`, `window`, `prior_sd`, `lam`, `trait_sd`). `tab=panel`, the automatic
  designer, still works but is no longer linked: the Design panel page is the curated panel.
- Tiers always count all 27 conditions (no Active in, no condition picker; an older link's `trait` is ignored): the
  Table only filters after scoring.
- Table filters: `tier`, `region`, `chrom/start/end`, `gene`, `min_maf`, `assay`, `known`, `min_score` (the Score
  column's slider), `hide_*`; Chromatin: `tissue` (several), `maturity`, `sex` and `act=active`, SNPs in a robust ATAC
  peak (or an active state) in at least one of those conditions, a filter only. `tier`, `region`, `assay` and `term`
  take several values, comma-joined or repeated: any of them. `region` is the Consequence column's filter: missense
  (protein-changing), synonymous, cds, splice, utr5, utr3, exon, intron, intergenic, and the Overview's groups coding
  and UTR.
- The filters are the Table's selection, kept per job (`selection.json`): the Table tab link returns to it, the Panel
  designs from it and compares it with a chip, the Export tab offers it ('Table selection'). The Overview always shows
  the whole list with tiers for all conditions, and its links start a new selection.
- Each filter sits on its column (a funnel in the header, `_dd.html`); a hidden column has no filter (Columns shows it)
  and a filtered column always shows; Flags is a default column.
- The selector column (+/−) takes single SNPs out of the selection by hand (`exclude=<row>`, `include=<row>`,
  `include_all=1`; kept in `unselected.json`): the Table shows only the + rows unless asked (`picked=out`: only −;
  `picked=all`: both, the − dimmed), and the Panel, Export, downloads and Add to panel leave them out.
- `&snp=<row>` opens the SNP's evidence card in the Table's drawer:
  - a bar with its +/− switch (key x) and the previous and next rows of the table (keys k and j, across pages), then
    one top row (+/−, tier, SNP, gene, copy, previous/next);
  - the score: a block per evidence term, as wide as its points, largest first, labelled like a chip, with dashed lines
    at the tier cut-offs and = score on the right; under it the key facts (not what a block or the heading says; a
    GWAS job's p, beta and PIP) and caveats;
  - foldable sections: the functional evidence at the locus (a mini locus browser of the SNP +- 10 kb: your SNPs
    (faded when not selected), genes, public variants, GERP and robust ATAC peaks, with the SNP's peak per condition
    in a wedge under it); TF motifs (when the SNP changes a JASPAR 2024 motif: up to three logos on the + strand where
    they sit, the reference sequence with the SNP's column outlined and its alt allele under it, both alleles' scores
    against the match cut-off; `locus.motif_hits` recomputes them from the release's motif.meme and the genome); as a
    marker (its header: the assay check, GC, MAF, LORe, A/T or C/G; the flank in a box (a copy icon beside it) with
    long runs underlined and public variants' offset, alleles and MAF on hover; one duplicate-copy line; the Design
    panel and its chip); and context;
  - a SNP taken out stays in the table while its card is open. 'Open locus browser' widens the drawer over the page to
    the browser at that SNP (20 kb), and 'Back to the card', Esc or the browser's Back return to the card and table as
    they were (a lollipop of another SNP opens its card; other pages open in a new tab).

### Design panel

- A curated panel of whole Table selections from any results ('Add to panel', the cart), compared with an existing
  chip, its assay readiness and vendor files (all, or the SNPs not on the chip).
- One browser's only: an HttpOnly cookie names its folder `results/panel-<uuid>`, never a URL. On a server it is
  deleted `SNPPORTAL_KEEP_HOURS` (30 days) after it was started (its `created` marker); locally (`SNPPORTAL_LOCAL`) it is kept until cleared.
  Its TSV, scored again, brings it back.
- Two equal columns (sources, chip and downloads; at a glance and the genome figure), then the SNP list: 50 rows
  (`show=all`: up to 2,000), problems first (assay fail/warn, MAF below the designer's minimum, LORe, a kept neighbour
  within the minimum spacing) or by genome (`order=genome`); with a chip, its status per SNP (on the chip, near and
  how far, new) and `chip=new` for the new ones only.
- +/- drops a SNP by hand or puts it back (POST `drop`/`keep`, kept in panel.json 'dropped'): dropped SNPs stay in the
  list, dimmed, and leave the counts, figure and downloads.
- Other chips beside the panel's chip (`chips/<slug>.parquet`) and 'Chips side by side' (lib.panel.chip_matrix);
  'Upgrade <chip>' (lib.panel.upgrade): its markers that pass call rate and HWE in your population, then the panel's
  SNPs not on it, gaps first, up to a size; panel/upgrade/ downloads every marker kept, dropped or added. A chip on
  another assembly is placed by its flank sequences ('positions on another assembly', snpscore.placement), each
  placement checked against the genome and the chip's rs IDs; the card says how many were placed, why the others
  were not, and where flank and rs ID agree (snpscore.placement.describe).
- Your population (local installs, lib/population.py): a VCF with genotypes or a frequency table, counted as it
  streams (af, maf, n, call rate, exact HWE p) into `populations/<slug>.parquet`; the upload is deleted.
- Probe uniqueness (lib/uniqueness.py): each SNP's flanks against its gene's Ss4R ohnolog regions, from the local
  genome, into `uniqueness.parquet`: the Duplicate column and the counts.
- The design report (panel_report.py): `panel/report/` and `projects/<name>/<n>/report/`, two A4 pages.
- Your tracks (mytracks.py, `/snp/tracks/`): a user's own BED files (chromosome, start, end; optionally a name, score,
  strand and itemRgb colour), converted to `track.parquet` (the release's chromosome names, sorted, with a running
  `max_end`) and `track.json` in a folder named by an unguessable id; the upload is deleted. A local install keeps
  them in the data folder's `tracks/<id>/` until deleted; a server in `results/track-<id>/`, listed for the browser
  that uploaded them (the signed `snpportal_mytracks` cookie) and removed with the results. A gzipped file is checked
  whole first (500 MB unpacked at most); names stay as written on another species' pages (`mytracks.asis`). The Locus browser draws the
  tracks of the page's assembly first (`browser.tracks_group`: the file's colours, else `palette.USER_TRACK`; the
  name, position, strand and score on hover; hidden tracks left out); the Table's Location filter offers 'Inside my
  track' (`?track=<id>`, an ASOF join: start < pos <= end; intervals sharing a start share `max_end`). On a server a
  track filters only the results its owner opened with it (`mytracks.allow`, `usable`): their links keep working, but
  the id can't be pasted into another list's Table to map the track; a track that is gone, or on another assembly,
  keeps no SNP and says so. Tracks are never scored: no tier, Overview or card
  changes, and the standalone SVG download leaves them out.
- Saved projects (local installs, projects.py): `projects/<name>/v<N>/` in the data folder holds panel.parquet (the
  kept SNPs with their annotations), the chip, the populations, the other chips, the uniqueness check and meta.json;
  versions are compared, downloaded, exported and imported as a zip, and opened in the Design panel again.
- A panel holds SNPs of one release (panel.json `release`). With several releases installed (local), a job's pages, a
  Design panel and a saved version read their own release (`jobs.for_request`, the request's context variable); the
  Releases page (`/snp/releases/`) picks the one new work uses.


Search (`search.py`): positions and regions, rs IDs (the catalogue's, else `snpscore.rsid` on the release's EVA release 9
table, with the ICSASG_v2 position in the hit), ICSASG_v2 positions (`ICSASG_v2 25:28656101`, `v2 ssa25:...` or a v2
GenBank accession such as `CM003303.1:28656101`: the Ssal_v3.1 variant of the rs ID at that v2 position in `rsid.parquet`),
genes by Ensembl id or name, catalogue name, NCBI LOC symbol (only where Ensembl's description cites the NCBI gene id:
about 1,700 of 59,000 genes), ortholog symbol or description. Help's Files and search documents rs-ID-only uploads (`#format-rsid`).

Locus browser groups, top to bottom: Genes and variants (your SNPs, published loci, genes), Public SNPs (a combined
row with a segment per dataset at each site; opened, one row per dataset with height = MAF: the 504-fish panel, its 12
AQUA-FAANG fish, the Synchrosmolt parents; colours in `palette.SNP_SETS`), Predicted allele effects (in a release
with score layers, such as the 14 ChromBPNet models': one row per model and a lollipop per scored SNP, its height the
size of the change; up and red where the alt allele is predicted more accessible, down and blue where less, as the
ChromBPNet scorer's own browser track colours them, `palette.EFFECTS`; small and pale where p >= 0.01 against the
model's null, hollow outside the model's own training peaks; a combined row, the strongest model at each SNP as the
Table's Scores column names it, with dashed lines at the change the tiers count, and every model's row when opened,
G 2026-12-08 and 2026-12-11), Base contributions (each ChromBPNet model's DeepSHAP contributions, read live from its
release on salmobase once the page has loaded: a combined row stacking the tissues, a row per model when opened, the
reference bases as letters from 300 bp; a grey line where the model has no values; G 2026-12-11), Regulatory elements, Chromatin states,
Functional assays, TF motifs (public SNPs in robust peaks that change a motif match: ticks, the two largest changes
enlarged in wedges below them, and from 150 bp every changed motif's logo over the reference sequence; windows go
down to 60 bp) and Other annotation (Ensembl regulatory, GERP constrained, pike alignment, molQTL leads; G,
2026-11-27). LORe regions are hatched on the chromosome track only. The marker line runs behind the tracks' data, snaps
to the public SNPs and known loci within 5 px of the mouse (the tracks' `data-snap`), and once pinned its tag on the
ruler copies `chrom:pos`. The download button gives a PDF of the tracks as shown (G, 2026-11-28): portal.js gathers
every visible row's SVG, the labels and the pinned line into one SVG once the open groups have loaded, and
`POST locus/pdf/` adds a title and the provenance and converts it with `lib/pdf.py` (plain Python: the SVG the portal
draws, base-14 Helvetica text); without JavaScript the link gives the single-SVG figure as a PDF. The AQUA-FAANG rows come from the release's tracks.yaml plus
`snpportal/lib/tracks_added.yaml`: tracks published after the release (salmon gill ATAC-seq of 2026, gill states and
peaks, the ImmunoMap), added to a registry of the same hub that lacks them (`snpdata tracks --added-since
<release>/tracks.yaml` writes it); `lib/tracks.UNUSED` leaves out the libraries the AQUA-FAANG README says weren't used.
The tiers and the Combined peak row count the release's own conditions: 27 from release 2026-11-20 (gill and the
ImmunoMap's in vivo treatments included; G, 2026-11-20), 21 in 2026-11-05, whose pages show the newer rows only
(DECISIONS #47-#48).

Public data on the pages (R1, R3-R8 of docs/ROADMAP.md 'Push 2'):
- Public allele frequencies are the 504-fish reference panel's (`public_af_af`, `_maf`, `_ac`, `_an`, `_ns`); the 12
  AQUA-FAANG fish's AF and DR2 are shown apart, labelled 'AQUA-FAANG 12 fish'. The card's scope line quotes the
  manifest's `population`. Gene pages and candidate lists name their site source (the release pool's VCF, else the panel).
- Known loci (`catalog/known_loci.tsv`): the Known loci page groups the rows by trait, with evidence badges (missense,
  GWAS lead, QTL marker, gene region; effect allele; caveats such as suggestive, strain-specific or position inferred,
  from the catalogue's evidence and caveat text). The card lists the nearest row and every other row within the
  catalogue window; the locus browser draws them in a 'Published' lane (filled diamond = effect allele stated).
- molQTL (`molqtl` columns): a card section (tissue, eQTL or caQTL, gene or peak, eigenMT-adjusted p, pi without a
  direction, citation and licence note), a Table column with its 'molQTL lead SNPs' filter (`molqtl=1`) and a
  locus-browser lane (read from `molqtl.parquet`). Weight 0: never counted in tiers.
- Predicted allele effects (the `chrombpnet` layer, release 2026-12-07: the 14 ChromBPNet models' scores of the
  1,581,477 public SNPs inside a training peak of any model, each the mean of the model's five fold models with its
  p-value): the Table's ChromBPNet column (shown by default after Chromatin; G, 2026-12-08: "a column for this in
  the table that we can filter on") names the strongest model with p < 0.01 and how many reach it ('↓ 40% Late
  somitogenesis · p 0.00031 · 13 models p < 0.01'; `results.set_text`), sorts by that change (`results.strongest_sql`)
  and filters by model (any of those ticked), a least change (|log2 FC| 0.2, 0.5, 1, or scored at all), p < 0.01 and
  direction, all in one model (`model`, `min_change`, `sig`, `way`; `results.effect_choice`: a filter only, the tiers
  keep their rule); its TSV holds the strongest model, its effect and p-value and how many models reach p < 0.01
  (`chrombpnet_model`, `_effect`, `_pvalue`, `_models_p01`), every model's columns being in the TSV of every
  column. The column is named after the layer when the release has one score layer ('Scores' otherwise). The card
  lists all 14 (p < 0.01 marked, the rest pale; `locus.effect_rows`), and the Locus browser has the rows above. A
  SNP the layer did not score shows 'not
  scored'; the card's Predict button runs the models for any SNP (below). Counted since 2026-12-08 (G; DECISIONS
  #53): 1 point when any model predicts |log2 FC| 0.5 or more, once however many (weights.yaml `variant_scores`).
  'Why this tier' calls the term ChromBPNet and the evidence names the model with the largest change that counts and
  how many do ('ChromBPNet Late somitogenesis |log2 FC| 0.74, 3 of 14 models'); the card's (i), the browser's
  group (i), Help's How scores are made, Why these weights and Data and citing, and the methods text say the rule
  from the rules in use (`results.score_rule`). The Tier rules mixer has a fader for the set ('ChromBPNet, any
  model') and one per model (0 in the standard rules), each with its least change and rank. Own rules saved in a
  browser before 2026-12-08 have no ChromBPNet weight, so they still count no score layer (`rules.compose`).
- Genetic map: the card shows female and male cM, the Table a 'cM (F/M)' column, and the (unlinked) Panel tab's designer a 'Min spacing
  (cM)' field with the map to use (`snpportal.lib.panel.design(min_spacing_cm=, cm_map=)`; a median cM spacing KPI), when the
  `cm` columns exist.
- Vendor checks (`tools.vendor_checks`, through `snpportal.lib.panel.vendor_checks`): each Export-tab vendor row shows its own
  include count and checks (Illumina Infinium bins, markers within 60 bp, alleles unknown), and the zip adds
  `vendor_checks.txt`; alleles are the list's, else the assay flank's (public) ones, as in the vendor files. Help's
  Files and search (`#exports`) explains the `Ssa<chrom>p<pos>` locus names, the bins' error 111 / warning 604 minimums and the
  `.provenance.txt` and `.lookup.tsv` sidecars.
- Coding consequences (`coding_*` columns, snpscore's VEP-lite): the Table's and the Panel's Region cell shows the
  consequence (missense, synonymous, stop gained, splice donor, ..., tooltip `p.Thr46Met · <transcript>`; a bare CDS
  says 'amino-acid effect not computed: <reason>' in its tooltip); the Consequence column's filter adds
  `region=missense` ('protein-changing': missense, stop and start changes) and `region=synonymous`; the card's score
  block labels it (`missense +3`; `results.tier_parts` gives the long form, `Missense p.Thr46Met (ENSSSAT00000230965;
  published as Met54Thr) +3`, the published label when the catalogue's residue or direction differs, one- or
  three-letter, on hover) and the card's closed Details add the transcript and codons; the variant
  page gets the same through `snpportal.lib.locus.annotate_position` (a position only: the 504-fish panel's alleles).
- Genomic-prediction priors: the Export tab's closed 'More formats' offers `format=priors` (snpscore's zip of BayesRC
  classes, GFBLUP/MultiBLUP sets, LDAK partitions and an annotation matrix), always for all SNPs (`scope=all`, whatever
  the selected scope: genomic prediction needs a class for every genotyped SNP).
- Benchmark: with `benchmark_molqtl.tsv` in the release, How scores are made shows one enrichment figure (log2 axis, 95% intervals)
  for known loci, caQTL and eQTL leads against matched controls, with `?download=benchmark.svg` and
  `benchmark_figure.tsv` (their '#' lines and `<desc>`: provenance, the PROVISIONAL tier rules and the release TSVs'
  own '#' lines), and one line under it: the known loci were partly chosen as missense, so their CDS enrichment is not a
  validation; without it, the one-line 'not yet validated' note stays.
- Upload QC: chromosome-name warnings (e.g. `HG993277.1`, an older chromosome 18) as alerts; `.2` GenBank names are
  accepted; the Design panel's At a glance labels snpscore's assay reasons.
- Data and citing (Help): layer population and licence, the AQUA-FAANG samples (ENA projects, BodyMap fish), a 'How to
  cite' list (wording PROVISIONAL) and the methods text for a paper. Gene pages, cards and the Known loci page link to SalmoBase gene pages.
- State colours: `palette.STATE_PALETTES` has the portal palette and AQUA-FAANG's itemRgb colours;
  `SNPPORTAL_STATE_PALETTE = 'aquafaang'` makes AQUA-FAANG's the default for every page and figure (G to choose), and
  the locus browser's Display options switch it per viewer (a cookie read by `palette.middleware`, kept in a
  `ContextVar` for that request). How scores are made shows the colours in its chromatin-state table.

Modules: `views.py` (score page, job status, results shell, downloads, delete), `results.py` (overview, table and
filters, figures), `locus.py` (locus browser, evidence card, variant page; `locus_svg.py` draws them), `explore.py`
(gene pages, known loci, candidate jobs, tour), `search.py` (resolver), `about.py` (the Help pages; `scoring.py`
has Why these weights), `panel.py` (the Design panel: Add to panel, sources, chip, SNP list, downloads), `tools.py` (the unlinked Panel
tab's designer and chip comparison; Export tab and every export format, via `snpportal.lib.panel` and `snpportal.lib.export`), `report.py` (printable report), `association.py` (GWAS upload, the Association
and Locus tabs, regional plot), `figures.py` (pure functions data -> SVG), `palette.py` (every colour). Templates extend `base_portal.html` and use the partials `_page_header`,
`_figure`, `_badges` and `_footer`; styles are in `static/snpportal/portal.css`, small enhancements in `portal.js`.

**Design rules.** Colours come only from `palette.py`: HTML gets CSS custom properties, SVGs embed literal hex (so
saved files keep their colours). No colours or inline styles in templates (a test checks). No prototype caveat
line on the pages and no PROVISIONAL or SYNTHETIC badges (a synthetic job's title says so; How scores are made, the report and every
download say the rules are provisional); figure cards show a title, an (i) and one download menu, with provenance only in the SVG's `<desc>` and the
downloads. Every SVG has `role="img"`,
`<title>` and `<desc>`; text colours pass WCAG AA (a test checks); focus is always visible. Checked for colour blindness
(deuteranopia, protanopia, tritanopia; no tier or portal-palette pair collides only under CVD; 'Ensembl regulatory' in
the card's score blocks is `palette.REGBUILD`, Okabe-Ito sky blue). Below 992 px, figures drawn 1200 px wide keep 0.8x
and scroll sideways in their card; at 992-1199 px 'More charts' stack one per row. Print: the card fits one A4 page
(10pt root, closed sections left out), the report two (8.5pt); salmobase's nav, header and footer and Copy buttons
never print. Checked in headless Chrome only (not Safari or Firefox print, not touch tablets).

**Privacy.** Results pages (also their 404s) send `Cache-Control: no-store, private` and `Referrer-Policy: same-origin`;
error reports from them and from the Score page (also its 'Genes or regions' list) carry no POST values, uploaded file
names, local variables or DuckDB message text; outbound links use `rel="noreferrer"`. Must-include ids are POSTed, never
put in a URL. The locus browser opened from a job (`key=`) only reads the tile cache, so the cache (kept for days) never
records where a job's SNPs are. 'Delete now' on a running job removes its job.json at once and the folder when the
worker's DuckDB connection has closed (the folder is its spill directory); the portal's own connections (read-only
ones too) spill into `results/.spill-<uuid>`, removed when they close. Failed jobs are locked down (0600) like finished ones. Log lines carry an event
name, `job_ref` (a hash of the key), counts and timings: never SNPs or file names. Exports are written to a temp file
in the job folder that is removed as soon as it is opened. Every export carries provenance (release, manifest and
weights sha256, preset, filters, panel hash, PROVISIONAL rules, SYNTHETIC inputs or chip, the equivalent `snpscore`
command): `#` lines in text files (`?plain=1` drops them), Parquet key-value metadata, `provenance.txt` in the bundle.
Vendor files say 'layout to confirm against the vendor's current template'.

## A Docker install (instead of the Python package)

The portal is also one Docker image per version (G, 2026-11-26), published beside the data releases:
`https://salmobase.org/datafiles/datasets/salmo-snp/docker/` holds `salmo-snp-<version>.docker.tar.gz`, its
`.sha256` and `latest.json`. salmobase's server runs it from there (../docs/SALMOBASE.md); on your own computer:

```bash
sh image.sh load https://salmobase.org/datafiles/datasets/salmo-snp/docker/salmo-snp-<version>.docker.tar.gz
docker run -d --name salmo-snp -p 127.0.0.1:8000:8000 -v salmo-snp:/data salmo-snp:<version> salmo-snp-server local
```

(`image.sh` is `deploy/image.sh`: it checks the file against its sha256, then `docker load`.) The first start
downloads the data release and the genome into the volume, every file checked, and scores the public sites for
comparison (`docker logs -f salmo-snp` shows it; a few minutes); later starts need no network until a new image names
a new release. Then open http://127.0.0.1:8000/snp/. As with `salmo-snp serve`, only this computer can reach it, your
lists never leave it, and results stay in the volume until you delete them. `-e SALMO_SNP_SPECIES=all` also gets
rainbow trout; `-e SALMO_SNP_DATA_URL=/copy -v <a copy of the published folder>:/copy:ro` works without internet. A
newer version: load its image, then `docker rm -f salmo-snp` and the same `docker run` with the new version (the
volume keeps the data and your results).

## Predictions on demand

G, 2026-11-25: "see the effect with a button in the snp card ... on demand from the server". The SNP card (the Table's
drawer and the variant page) has a section 'Predicted allele effect' with one button for the sequence models of the
release's assembly (`lib/models.yaml`: the ChromBPNet models of brain, ovary, testis, liver, muscle and gill for
Ssal_v3.1, G 2026-11-25 to 2026-11-30, then the ImmunoMap's head kidney after PBS, poly I:C and Vibrio and the
DevMap's five embryo stages (G, 2026-12-01), listed before their `scorer/` files are published: their rows say 'not
published yet' until the files are on salmobase, then they run with no new version; none for rainbow trout yet). The button runs them for that one SNP where the portal runs, and
the result replaces it, a row per model (G, 2026-11-30: one row each, so that it holds every model once all are
trained): each of the model's five fold models' log2 fold change as a dot and their mean as a line, every row under one
axis (the dots and lines in the place of the earlier bars of each allele's signal); whether the alt allele is predicted
more or less accessible, by the mean (G, 2026-11-29: DECISIONS #82, variant-scorer's summary across folds); in the
row's (i) bubble the log2 fold change and the folds' range, each allele's predicted signal, the held-out fold's rank
among the model's 100,000 random public SNPs (the mean's own once the release has `background_mean.npz`), how
peak-like the place is, the p-value against the model's shuffled null once the release has `null.npz` (P < 0.01
marked, #81; docs/CHROMBPNET.md "Significance") and the model's source. The notes (how to read it, the method, the
licence) are in the (i) at the top, and a closed fold, Profiles, holds each model's figure of the predicted signal with
each allele (the model's 1,000 bp as an 11-bp running mean, and 75 bp either side of the SNP base by base). It is
never counted in a tier (the tiers count the release's precomputed scores, above), and works for any SNP, in the
release's score layer or not.

- **The model's rules** are its release's own (`lib/predict.py`, after the release's `scorer/chrombpnet_predict.py`):
  both alleles in a 2,114-bp window, both strands averaged, every fold model and their mean (`--folds all`; the counts,
  each score and the profiles averaged; `folds='heldout'` gives the fold model that never saw the SNP's chromosome). The
  effect is the row's alt allele against its ref allele, whichever of the two the genome has; alleles written on
  the other strand are read on the genome's. `predict.self_test` compares it with the release's 200 test SNPs (the
  largest difference of the effect was 0.000005 on 2026-11-25).
- **It needs numpy and onnxruntime**, which the base install does not have: `pip install numpy onnxruntime` (the
  extra `salmo-snp[chrombpnet]`). Without them the card says so instead of offering the button. The demo's
  `deploy/update.sh` and the container install them.
- **The model's files** are fetched from the model's release on salmobase the first time they are needed (a manifest,
  two small reference files, and 25 MB for each of the five fold models), checked against
  the release's SHA256SUMS, and kept in `models/` beside the results folder (`SNPPORTAL_MODELS_DIR`). The SNP goes
  nowhere, and a job's SNP is named in the button's address by its job and row only. A model release can change in
  place (2026-12-01: its shuffled null and a new manifest), so once a day the release's SHA256SUMS is read again and
  the files it no longer lists as they were are fetched again (`lib.predict.refresh`; offline, the files kept serve).
- **Cost**: a fold model takes about 0.35 s on 4 cores and 0.85 s on one, and 150 MB while it runs; the six published
  salmon models' 30 fold models about 11 s on 4 cores, the nine's 45 about 16 s (2026-11-30); one prediction at a time
  in a process; the first fetches about 130 MB a model. The last results stay in the process's memory, nothing is written.
  `/snp/health/` says under `predict` which models the assembly has and whether the packages are installed.

## Breeder tools: assay QC, panel designer, chip comparison, exports

All defaults are PROVISIONAL and live in weights.yaml (`assay` and `design` blocks, listed in manifest `provisional`).

`snpportal.lib.panel.design(source, preset='all', n_target, min_spacing_bp, min_maf, backbone_fraction, max_per_gene,
max_per_element, require_assay_pass, exclude_flags, must_include, weights=, chrom_sizes=, table='v', out=None,
coordinate=None)`: `source` is an annotate/pool parquet (or TSV) path, or a DuckDB connection with a table or view
`table`. Parameters left None come from `weights['design']`. Steps: must-include ids first; a backbone of
round(n_target x backbone_fraction) SNPs, the best per genome-length-proportional bin; then the rest by
`design_score` = score.tier x tier_score / max + score.assay x (pass 1, warn 0.5) + score.maf x MAF / 0.5. Every pick
keeps `min_spacing_bp` (bisect per chromosome; `coordinate(chrom, pos)` can map bp to cM later), at most
`max_per_gene` per `gene_id` and `max_per_element` per `chromatin_id`. Filters: MAF (your `maf`/`af` column, else
`public_af_maf`; unknown passes), assay (`fail` dropped, or all but `pass` with require_assay_pass), and
`exclude_flags` (columns true or > 0, e.g. blacklist, lore, strand_ambiguous, flank_variants, near_chip). Tiers come
from `tier__<preset>` when present (pool, the portal's tiers.parquet); a parquet/TSV path without them holds the
tiers of the preset it was annotated with, so its tier columns are recomputed for `preset` with `weights` (the CLI
passes the release's; `synthetic=` names the layers that never count), and a connection's `tier` is used as it is. A
TSV/CSV source reads `chrom`, `id`, `ref`, `alt` and `genome_base` as text. Ties go to the lower row number.
Returns {`params`, `hash` (same input and params -> same hash and parquet sha256), `summary`, `selected`}; `out` gets
the source columns plus `source_row` (0-based row in the source), `selection_reason` (`must_include`, `backbone`,
`functional` = tier 1-3, `fill` = tier 4), `panel_rank` and `design_score`, ordered by panel_rank. `summary`:
`n_target`, `n_selected`, `n_rows`, `n_candidates`, `reasons`, `tiers`, `per_chromosome` [{chrom, n, length}],
`spacing` {min, median, max}, `largest_gaps` [{chrom, start, end, size}] (chromosome ends included),
`region_class`, `assay_status`, `missing_must_include`, and `binding` (why fewer than n_target were found).
`python -m snpportal.lib.cli panel` also writes `<out stem>.summary.json`.

`snpportal.lib.panel.compare_sql(rel, chip, window_bp, tier='tier')` adds `on_chip`, `dist_to_chip` (bp to the nearest
chip SNP on the chromosome), `near_chip` (<= window_bp) and `novel_functional` (tier 1-2 and not near_chip).
`compare(source, chip, preset, window_bp, gap_bp, pool=, weights=, chrom_sizes=)` returns `summary` {total, shared,
novel_functional, other (the three add up to total), chip_snps, window_bp, gap_bp, gaps} and `gaps` [{chrom, start,
end, size, filler: {chrom, pos, id, tier, source: list | pool} or None}] for chip gaps over gap_bp (design
`chip_window` 10 kb and `chip_gap` 1 Mb). `read_chip(path, release, out, max_snps=CHIP_MAX)` reads any input layout
through the aliases into chrom, pos, id, and stops with InputError past `max_snps` rows (5,000,000).

`snpportal.lib.export`: `provenance(manifest, weights, meta)` -> '# ' lines (release, manifest and weights sha256,
versions, preset, filters, panel, PROVISIONAL rules, SYNTHETIC when synthetic data contributes, the equivalent
command); `methods_text(manifest, weights, preset, release_dir, finemap=None)` -> methods paragraphs and references
(layer citations, each '; '-separated part once and 'DOI to add' where it has no doi:, GERP++, the catalogue's DOIs;
with `finemap`, the GWAS settings used, a loci and fine-mapping paragraph and Wakefield 2009); `export(source, fmt, out,
release_dir, preset, meta, include_failed, plain, flank=, template=, sidecars=True)` for tsv, parquet (provenance in
the KV metadata), bed, and the vendor layouts (`illumina`, `axiom`, `kasp`; columns per template version in
`TEMPLATES`, each 'layout to confirm against the vendor's current template'). A path source's tiers are recomputed
for `preset` as in design(). Rows keep the source's order (a connection's view is written in sorted `_row` ranges).
- Vendor files hold one row per SNP and no comment lines. `Sequence` is `<flank>[REF/ALT]<flank>` on the forward (+)
  strand, upper case, neighbouring public variants as IUPAC codes (N for indels); REF/ALT are the input's alleles
  (complemented for `strand_flip`), else the public site's. Flanks: illumina 60 bp (60-200), axiom 35 bp, kasp 50 bp
  (50-100). Columns: illumina (designstudio-2026) `Locus_Name, Target_Type, Sequence, Chromosome, Coordinate,
  Genome_Build_Version, Source, Source_Version, Sequence_Orientation, Plus_Minus, Species, Force_Infinium_I,
  Replication_Count` (iselect-2016 also available); axiom `SNP_ID, Chromosome, Position, Strand, Sequence`; kasp
  `SNP ID, Sequence, Position`. Locus names are `Ssa<chromosome>p<position>` (chromosome 0 off 1-29).
- Next to each vendor file: `<file>.provenance.txt` (the '# ' provenance, template, flank, left-out counts and panel
  warnings) and `<file>.lookup.tsv` (`locus_name, id, chrom, pos, ref, alt, topbot, allele_a, allele_b, two_probes,
  assay_status, assay_reasons, export_notes`: TOP/BOT by Illumina's rules incl. the sequence walk for A/T and C/G,
  with Illumina's A/B alleles).
- Left out: SNPs without known biallelic alleles or a full flank, and unless include_failed (then kept, with the
  reason in `export_notes`) assay fail and not_checked SNPs and, for illumina, SNPs whose TOP/BOT strand cannot be
  determined (code 103).

`--format priors` (`export.priors(source, out, release_dir, preset, meta, categories=None)`) writes a zip of
genomic-prediction prior files: `bayesrc_classes.txt` (SNP<TAB>class, no header, input order), `sets/<category>.txt`
(GFBLUP/MultiBLUP sets, which overlap), `ldak_partitions/partition1..K` (disjoint, covering every SNP), `annot.tsv`
(CHR, BP, SNP, a 0/1 column per category, tier_score, `active_<condition>` for the 27 conditions), `snp_lookup.tsv`
(only when some ids are missing: names `Ssa<chrom>p<pos>`), `README.txt` (provenance, category definitions and counts,
a methods paragraph, references) and `methods.txt`. Categories: tier1_2, active, coding (non-synonymous
`coding_consequence`, else region_class CDS), constrained, regulatory, none; a SNP's class is the first category it is
in, in the PROVISIONAL weights.yaml `priors: order`.

`bundle_zip(out, source, release_dir, preset, meta, formats, svgs)` zips the exports, manifest.json,
weights.yaml, methods.txt, provenance.txt, README.txt and figures/*.svg. `filename(fmt, release, preset, tag)` names
files `snpscore_<release>_<preset>[_<tag>][_<vendor>].<ext>`.

## Locus views and remote tracks

`snpportal.lib.locus` serves the portal's locus browser, card and variant page from the release (BED coordinates; SNP `pos`
1-based): `locus(release, chrom, start, end)` returns every lane of a window up to 2 Mb (gene models, one isoform per Ensembl gene;
`isoforms()` gives every Ensembl and NCBI RefSeq transcript of the window for the Genes group's 'All isoforms' rows, peaks with their
21 states, regbuild, GERP, blacklist, LORe, public variants, known loci); `parse_region(text, release)` reads
`25:28,980,000-29,010,000`, `ssa25:28.98-29.01Mb` or `25:28996360` (aliases through alias.parquet);
`signal(tracks, chrom, start, end, cache=)` and `segments(...)` read bigWig/bigBed tracks from `tracks.yaml` on a fixed
public tile grid (cache keys never hold a user's position; a track that misses the 4 s deadline is None);
`annotate_position(release, chrom, pos, ref, alt, trait)` annotates one position on the fly (same row as a full
annotate). Remote files are read with HTTP range requests by `snpscore.bbi` and `snpscore.fasta`, https only and
only on allowlisted hosts (`SNPSCORE_ALLOWED_HOSTS`, default salmobase.org and ftp.ensembl.org); set
`SNPSCORE_CA_FILE` when Python lacks CA certificates. `snpdata tracks` regenerates `tracks.yaml` from the
salmobase track hubs.
