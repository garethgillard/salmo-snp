# snpportal: notes

The web portal: a Django app that runs scoring jobs with ../snpscore against a release built by ../snpdata, shows the
result and exports it. Users run it locally (`salmo-snp serve`, snpportal/serve.py); the live site goes on salmobase
later, linked from salmobase by a button (G, 2026-11-03). Read
../AGENTS.md first (plan, rules, biology decisions); README "How it works" describes job folders and modules.
`snpportal/lib/` is plain Python with no Django (locus data, panel design, exports, the track registry); its pytest
tests are in `tests/`, the Django ones in `snpportal/tests*.py`.

## Where it runs
- On users' own computers, the main product (G, 2026-11-03): `salmo-snp serve` (serve.py) sets `SNPPORTAL_LOCAL`, so
  results stay until deleted and the Score, Help, Design panel and Run locally pages say they are on this computer.
- The public demo (no password) on an NREC VM, https://158.39.75.9/snp/ (G, 2026-10-12): gunicorn behind Caddy, results
  kept 30 days (G, 2026-11-26). Code goes there only when G says so (G, 2026-11-06; ../AGENTS.md "Deploying the NREC demo"): the
  manual `deploy` workflow runs the tests, then `deploy/update.sh` on the VM; a stale public pool is replaced by the
  one published beside its release on salmobase when that fits (`deploy/species.sh`; G, 2026-12-08: the Orion chat
  publishes them), else the workflow sends one built on GitHub's runner, about 40 minutes a species (README
  "Deploying the demo"); merging to main deploys nothing. A new data release goes up with `bash deploy/nrec.sh nrec
  158.39.75.9 158-39-75-9.sslip.io`, which needs G's Mac (the VM's SSH key and the release folder); always pass the IP
  address, as the script rewrites the Caddy sites and allowed hosts from the names it is given.
- salmobase, being prepared (G, 2026-11-25; ../docs/SALMOBASE.md is the brief for the chat on Orion, which installs
  and updates it). salmobase runs under Docker Compose with Apache inside its `app` container (its repository:
  gitlab.com/elixir-nmbu/salmobase), so the portal is a container of its own on salmobase's network
  (`deploy/compose.salmobase.yml`; `deploy/server.sh` in the image of `deploy/Dockerfile`), reached by the name
  `snp` from one block in salmobase's Apache file. It serves everything under /snp/ (its static files under
  /snp/static/). `SNPSCORE_SALMOBASE` names the server's datafiles folder: settings.py finds the releases folder
  and the default release there, and snpscore reads tracks, genomes and model files from it (`bbi.local`). Nothing
  may write under it (tests_server.py). Being a second Django on salmobase's host name, its cookies have names of
  their own (settings.py) and, on a server, the path /snp/ (`jobs.cookie_path()`: pass it to every cookie set).
- Trying a deployment in a cloud session: `dockerd &` starts Docker; build with `--secret
  id=ca,src=/root/.ccr/ca-bundle.crt --network host` and the proxy as build args (HTTPS_PROXY), so pip trusts the
  session's proxy. Apache is the `httpd:2.4` image (apt has no apache2 here); a mock of the server's datafiles
  folder is hard links (`cp -al`) of the releases, genome and model in ~/.local/share/salmo-snp.
- Run `python -m django ...` from snpportal/ or from outside the repository, never from its root: there the
  `snpportal/` folder hides the installed package, and Django finds no management command (server.sh changes to its
  data folder for this).
- The demo from its Docker image (G, 2026-11-26): `deploy/update.sh image [version]` (the deploy workflow's `image`
  input) runs the image published on salmobase in the place of the checkout's gunicorn, with the VM's folders and
  settings, and never builds a pool there (`SNPPORTAL_POOL_BUILD=0`, read by snpportal_prepare); the checkout's deploy
  is the default and the fallback (README "Deploying the demo"; tests/test_deploy.py).
- The demo's deploy scripts (2026-11-25): `deploy/update.sh` checks the commit out and then runs that commit's own
  steps (so a change to them needs one deploy, not two), and `deploy/species.sh` fetches only the files of a new
  release that no release on the VM holds with the same sha256, and no genome it has. Both are tried on a mock of
  the VM's folders (tests/test_deploy.py; `SNPPORTAL_ROOT`).
- Old releases on the demo (G, 2026-11-25): at each deploy `deploy/species.sh` removes from /srv/snpportal/releases/
  a release the code no longer names, once no job, Design panel or saved project kept there was made with it; it
  never touches the default release or the genomes, and removes nothing when it could not look (tests/test_deploy.py).
- Health: `/snp/health/` (JSON, no content) and a Django system check (`manage.py check`: the release re-hashed).
- Model predictions (G, 2026-11-25: "that useful track from chrombpnet to show effects"): a release's score layers
  (format variant_scores; the first is the gill ChromBPNet model's; since 2026-12-07 the 14 ChromBPNet models as one
  layer of format variant_score_set, each model its own entry in `jobs.score_models()`, with its layer's flag column,
  group and short name: the Table's ChromBPNet column names the strongest model with p < 0.01, `results.set_text`,
  shown by default, sorted by that change and filtered by model, change, p-value and direction, G 2026-12-08:
  `results.effect_choice`, its TSV the strongest model, `export_select`; the
  card lists all 14, `locus.effect_rows`; the browser a combined row, the strongest model at each SNP, and opened a row
  each, G 2026-12-08: browser.combined_effects) are the Locus
  browser's 'Predicted allele effects' group (browser.scores_group: a lollipop per scored SNP, G 2026-12-11, up and red where the alt allele
  is predicted more accessible, down and blue where less, `palette.EFFECTS`; height = the size of the change, browser.EFFECT_FULL; dashed
  lines at the change the rules in use count, browser.counted_change) and the Table's ChromBPNet column and the
  card's chip, with an arrow (results.score_text). The words come from the layer's `direction` and `reference` in
  layers.yaml (jobs.score_words). A score layer counts only as weights.yaml says (`variant_scores`): since 2026-12-08
  the ChromBPNet set, 1 point from |log2 FC| 0.5 in any model, once (G; ../AGENTS.md "ChromBPNet counted"); the
  texts that say so come from the rules in use (`results.score_rule`: the card, the browser's (i), Help), and the
  mixer has the set's fader ('ChromBPNet, any model', `jobs.score_sets`) before one per model. What Predict shows is
  never counted.
- Base contributions (G, 2026-12-11): each model's contribution bigWig (lib/models.yaml `contributions`, in the model
  release's tracks/) is the Locus browser's 'Base contributions' group under the effects (browser.contrib_group),
  fetched by the page once it has loaded (the `assay` view, `assay=contrib`; a slot in `groups`), read live like the
  AQUA-FAANG signal on a tile grid of its own (lib.locus.contributions: each bin's highest and lowest value smoothed
  over 10 bp, `envelope`; the bases themselves from 300 bp, `bases`, letters). A grey no-change line means the model
  has no values there (away from its training peaks). Its tests write SYNTHETIC files where a salmobase server keeps
  them (SNPSCORE_SALMOBASE), so that no test reads salmobase.
- Predictions on demand (G, 2026-11-25; one button for every model, effects first: G, 2026-11-26; gill and liver, then
  brain, ovary and testis: G, 2026-11-28; the mean of each model's five fold models, the folds as dots and the mean
  as a line: G, 2026-11-29, DECISIONS #82; those in the place of the bars, a row per model under one axis, the notes
  in an (i) at the top, the profiles in a fold, no text beside the button: G, 2026-11-30, so that every model fits
  once all are trained; muscle and the ImmunoMap's three head kidney models, these listed before their scorer files
  are published, `lib.predict.NotPublished`: 'not published yet' until they are, G 2026-11-30, the first release;
  the DevMap's five stages the same way, G 2026-12-01, all 14; a model release changed in place, as when its null is
  published, is fetched again within a day, `lib.predict.refresh`): the
  card's 'Predict' button runs every sequence model of the assembly (name
  'all'; one model by its name) for one SNP in this process (predict.py; lib/predict.py holds the model's rules,
  lib/models.yaml the models by assembly). numpy and onnxruntime are imported only then and are an optional extra:
  nothing else may import them, and the pages must work without them (the card then says how to get them). A job's SNP
  is named by job and row in the address, never by position. The button undoes the results page's hx-select, which the
  drawer inherits. README "Predictions on demand".
- Tracks AQUA-FAANG publishes after a release (2026: salmon gill ATAC-seq, the ImmunoMap) go live with a deploy:
  `snpdata tracks --added-since <release>/tracks.yaml` (in ../snpdata) regenerates tracks.yaml and writes
  `snpportal/lib/tracks_added.yaml`, which lib/tracks.load_tracks adds to a release registry of the same hub.

## Species
- A release is for one species (manifest `species`). `jobs.species_releases()` gives one release per species: the
  default (`SNPSCORE_RELEASE`), and the newest of each other species under `SNPPORTAL_RELEASES_DIR` (a local
  install's releases/; a server's folder of extra releases, with `SNPSCORE_GENOME_DIR` holding every genome).
- The species bar (base_portal.html, top right; POST /snp/species/ sets the `snp_species` cookie) picks the species
  for new work; job, panel and project pages read their own release whatever the cookie says (`jobs.for_request`).
- Pages and constants are written for salmon. `jobs.wording()` rewrites an HTML or SVG response of another species'
  release in one place: assembly, older assembly, the number of conditions, chromosome names, and the pairs in the
  release's `species.wording`. Write new salmon-specific text plainly, then add a pair there if trout needs another
  wording; things that are data (examples, default locus, searches, samples, citations) come from the manifest.

## Look like salmobase
- Pages extend `snpportal/base_portal.html` (which extends `salmobase/base.html` and fills its blocks `head`, `content`, `scripts`). Bootstrap 5.1.3 and jQuery are already loaded there.
- Interactivity with htmx (one script tag, with SRI); no frontend build step, no chart libraries: figures are server-rendered SVG from `figures.py`.
- Python 3.11 or newer, Django 5.2 LTS and DuckDB 2 (../AGENTS.md "Rules"); the portal gets its own container on
  salmobase, not merged into its Django (G, 2026-10-28).

## Keep it small
- Few files, little code, readable. Don't add tests for every edge case.
- No Django models or database until there's something to save (e.g. saved panels): state lives in job folders.
- Ask before adding a dependency.
- The guided tour and Help are made final for 1.0 (G, 2026-11-26): until then a change does not retake the tour's
  screenshots or rewrite Help, only corrects a statement it makes false (G asked for Help's new layout, 2026-11-28). Then: `python manage.py tour_images` (a
  running portal). The tour retaken for 0.1.0 (G, 2026-12-01: "check the tour slides, that the information is up to
  date and clear and easy to follow the standard steps of analysis"): its slides in the order of an analysis (Score,
  overview, Table, card, locus browser, Design panel, GWAS, browse and help), each shot's `height` and `ratio` for
  pages that fill the window. A slide for the predicted allele effects (G, 2026-12-08: "Add something about it to the
  tour as well so it's clear it's there to use"): 'effects', after the card, on the public SNPs example filtered to
  the SNPs whose score counts ChromBPNet (`term=chrombpnet`), with the card's sections folded (the shot's `fold`);
  the card and locus slides retaken with it. `tour_images --only <slug> ...` retakes some slides and keeps the
  others' boxes in tour.css.
- Your own tier rules (G, 2026-11-26; rules.py): the Tier rules mixer (`_mixer.html`, included by score.html and
  results.html; portal.js) keeps a user's rules in the browser (localStorage "snpportal.rules": the scoring blocks as
  JSON). Forms that start a job carry `data-sp-rules`, so they send them (`rules=`); `rules.for_job` checks them and
  `jobs.create(rules=...)` writes them as the job's weights.yaml (`custom_rules` in job.json). On a results page the
  mixer previews tiers (rules_preview) and Apply re-tiers the job in the queue (`jobs.retier`: tiers.parquet,
  summary.json, the own background; panels/ and loci/ removed). A new job-starting form needs `data-sp-rules`.
  Its Focus (G, 2026-11-26) is the job's presets.all (`jobs.focus(folder)`); name the conditions tiers count with
  `jobs.trait_label(trait, folder)`, which says 'your focus: gill' for such a job.
- Tier rules: a job, a Design panel and a saved version each keep the weights.yaml their tiers were made with (a
  panel's is its first source's). Read them with `jobs.weights(folder)`, `jobs.rules_sha256(folder)`; the rules in
  use with no folder (`snpscore.score.rules_file()`, never `snpscore.score.WEIGHTS`). The public pool only with
  `jobs.pool_file(folder)`, which gives it only when it was scored with that folder's rules.

## Design system
- Data first (the overhaul of 2026-11-26, G: "simpler design so that the data is the focus. I like our salmo-cells
  design a little more"; Claude's choices, for G to review): a white page; structure from whitespace, type and 1px
  hairlines, not boxes. A `.sp-card` is for a figure or a repeated item only, never a frame inside a frame; text pages
  are `.sp-section`s at `.sp-prose` width. portal.css's "== foundation ==" sections hold the tokens and shared
  components; each page keeps its rules in its own "== page ==" section.
- Colour roles: ink, ink-2 and muted text, hairlines (`--sp-line`, `--sp-line-2`), salmo-cells' warm neutrals
  (palette.GREY). The accent (salmobase blue) only for the one primary action of a view, the current page in the top
  bar and keyboard focus; every other button is quiet. Colour otherwise belongs to the data (tiers, states, regions,
  tissues, effects) and to status (ok, warn, fail: always with a word or an icon).
- One type scale (`--sp-fs-xs` 12 to `--sp-fs-2xl` 26 px), weights 400 and 600, sentence case, no letter-spaced capitals;
  mono only for sequences and code.
- Icons: one line set (salmo-cells' shapes), `{% icon 'name' %}` (snpportal_tags.ICONS). Icons name places and label
  icon-only controls; actions are words. ★ is the one known-locus mark.
- The top bar (G, 2026-11-27): the push-pin mark (a blue pin in a track, a warm grey ATAC peak behind it) as tall as
  the bar and the name in salmobase's title font, Comfortaa (bundled, static/snpportal/vendor), icon and label links, then
  the species switch and the search box at the far right; no line under it (no About button since 2026-11-28: Help
  holds it all). The footer: release, tour, How scores are made, Data, citation, privacy, Run locally; at the right
  "© 2026 NMBU · Gareth Gillard". One fold pattern
  (`.sp-more`, `.sp-cs`: a title row, a chevron at the right); one tab style: no line under the row, the open tab
  underlined in ink. Little space between the top bar and a page's title.
- A result (G, 2026-11-27): its name, a size smaller, with an edit icon (renames it), in one row with the tabs; no
  buttons beside them (the report is printed from Export, results are deleted from the Score page's list); a tab
  never scrolls the page down. Overview: no key number, the bars from the top, the assay check's boxes with a dark rim,
  the genome map's legend on one line. Table: a chip per score band that switches its SNPs on or off (all on at first;
  a hovered chip greys), the Score column narrow with the number centred; the Chromatin colours and ~NAME
  behind (i) icons in their column titles. From 992 px the Table tab fills the window, footer included, and the page
  never scrolls: the table's box takes the height left (the same with or without a card) and scrolls inside, Weights
  and Columns stay at the right of the toolbar's first line, and a SNP's card is a column from under the top bar to
  the footer (as the trout table had); Weights opens the Tier rules mixer. Export in four labelled
  parts: Print a report, Add to your Design panel, Pick markers automatically, then Download. The printed report fits
  one A4 page (the top 8 SNPs).
- The Score page (G, 2026-11-27 and 28): two columns that run on their own. On the left the title and right under it
  the tabs and inputs; on the right, its heading in line with the title, 'Try an example' (short example buttons,
  counts as 53k) and the tour link, then 'Your results' (each result with its species, size and time under its name),
  then 'Your panels' (the Design panel and the saved ones: opened, renamed, versions, deleted from there); along the
  bottom, just above the footer, where results are kept (Running locally: ...). The footer in view (G, 2026-11-30):
  from 992 px the page fills the window, its lists at the right scroll inside their column (`contain: size`) instead of
  lengthening the page, and the gaps are small enough for a 1280 x 720 window. The tabs SNPs, Structural variants, GWAS
  results, Genes or regions; each tab ends with one row, a Name box (the date, or the chosen file's name; editable) and
  the Score button at the right (on hover a ring of the score bands' blues turns slowly round its edge, with a soft
  glow; nothing else moves: G found moving pixels sickening), then Evidence weights: whether this browser's own tier
  rules are set, and the button that opens the Tier rules mixer (one way to set them since 2026-11-28; `_weights_fold.html`).
  Pasted positions convert from another assembly like a
  file's (Positions on, above the weights). Results are renamed from the Score page's list or the results page.
- Help (G, 2026-11-28: "Move all of the about section into the help page ... Have a contents box for navigation ...
  not too many horizontal lines"): the Help button opens Getting started; six pages (about.HELP_PAGES, in this order:
  Getting started, Files and search, How scores are made, Why these weights, Data and citing, Run it locally) share
  `_help.html`, a contents box at the left (sticky; above the page on phones) listing every page, the open one with its
  sections, the one in view marked (portal.js). Sections are spaced, not ruled; long details are folds (`.sp-fold`, a
  chevron and a title, no lines); prose about 70 characters a line. The About pages' old addresses redirect. Keep the
  wording the trout release's `wording` pairs replace (the conditions and chromatin-state sentences on How scores are
  made) word for word, or change the pairs with them.
- The Design panel (G, 2026-11-28): its title is the panel's name ('Designed panel' and the date and time it was
  started, until renamed), with the edit icon, Save and New beside it, then its saved state; Download first, At a
  glance and the genome on the right; the printed design report has a 'Before ordering' checklist and the marker list.
  Saved panels are 'projects' in the code and panels on the pages.
- Words: one name per thing (Tier, SNP, position, Known locus, Design panel only for the panel page, condition, window
  for the region around a gene, Print report).
- G's answers on the overhaul (2026-11-27): one Score tab for SNPs, a file or pasted lines; the 'why this tier' bar
  draws where a SNP is in a gene (CDS, synonymous, splice, UTR) in the Overview's coding colour, so tier blues mean
  tiers only (locus_svg.TERMS); the Table's column is 'Gene region' (not 'Consequence'); from 992 px the SNP card
  beside the Table runs from under the top bar to the footer (_drawer.html, portal.css "the Table tab").
- The Locus browser (G, 2026-11-28): no line under its controls or above its first group; LORe hatched on the
  chromosome track only; the marker line behind the tracks' data, snapping to public SNPs and known loci, its pinned tag
  copying chrom:pos; the download is a PDF of the tracks as shown (lib/pdf.py converts the SVG the portal draws: keep
  new figure features within what it draws, or extend it; tests/test_pdf.py).
- Every colour lives in `palette.py`; templates and `portal.css` use classes and `var(--sp-*)` only (tested). SVGs embed literal hex.
- New pages extend `base_portal.html`; figures use the `_figure.html` card (title, (i) definition, one SVG/PNG/TSV download menu; provenance only in the SVG `<desc>` and downloads).
- No prototype caveat line on the pages (removed 2026-10-11: a dev version); How scores are made, the report and every download still
  say the rules are provisional. No PROVISIONAL or SYNTHETIC badges: a synthetic job's title says so.
- Panels, filters, card sections and export columns render only when their column exists in the result.
- `hx-boost` only on links and forms that stay on the same page (a boosted file or other-page link swaps in nothing; tested).
- Structural variants (G, 2026-11-24): SV jobs (`input_kind` sv, `snpscore.annotate_svs`) use the SNP pages; their result
  has `end` and `length` (`results.is_sv`), which the pages check. Write SNP wording plainly: `jobs.sv_wording` turns
  "SNPs" into "SVs" on an SV job's pages (not "published SNP", "SNP chip", the site's name). No panels, vendor files or
  priors for SVs.
- Results tabs: Overview | Table | Export; GWAS jobs (G, 2026-11-29): Association | Locus | Table | Export, no Overview.
  Association has the Overview's look: the summary in one row above the Manhattan plot (`results.gwas_figures`,
  'summary_wide'; stacked under 992 px), the loci with a Settings menu, then More charts and Upload check as fold rows
  (`_association.html`); Locus a button per locus, its regional plot and credible set (`_gwas_locus.html`). The old
  `association/` and `association/region/` addresses redirect to them. Tiers count all 27
  conditions unless the user's tier rules focus on some (the mixer's Focus: tissues, maturity and sex, G, 2026-11-28;
  the job's presets.all; no trait picker otherwise); the curated panel is its own page (Design panel, `panel.py`). Two ways fill it, side by
  side at the top of the Export tab (G, 2026-11-27): Add your Table selection, or Pick markers automatically (the
  picker, `?tab=panel`, not in the tab bar: Export stays highlighted), whose own Add button sends its markers as a
  source. The Design panel page links the picker for each of the browser's SNP lists.
  View state lives in whitelisted GET parameters (GWAS links keep the fine-mapping settings); derived files are
  cached in the job folder by a hash of their parameters (`panels/<hash>.parquet`, `loci/<hash>.parquet`), so the
  same URL gives the same file. User SNP names (must-include ids) are POSTed, never put in a URL.

## Provisional (G to confirm)
Thresholds and defaults live in snpscore's weights.yaml (`assay`, `design`, `finemap` blocks, copied into each job),
in tracks.yaml `defaults`, or in a named constant; How scores are made, the report and every download say they are provisional. Portal-side ones:
`SNPPORTAL_MAX_VENDOR_SNPS` (50,000 per vendor file), `SNPPORTAL_MIN_FREE_GB` (2: a server makes no new job with less disk free, as results stay a month), `SNPPORTAL_MAX_CHIP_SNPS` (1,000,000 chip markers), the panel gap highlight (3x the mean spacing, rounded), the
candidate flank (50 kb around a gene), the Manhattan thinning (p > 0.01 thinned to the top SNP per 50 kb),
the regional plot window (lead +- credible set + 20 kb, 50-250 kb), the GWAS loci cap (`association.MAX_LOCI`: the 200
strongest loci are listed and fine-mapped) and the settings form's suggestive-p ceiling (0.01); Push 3: the probe
uniqueness check's cap (`panel.UNIQUENESS_MAX`, 5,000 SNPs), its 50 kb margin and 2 Mb region cap (lib/uniqueness.py)
and its 7-nt seeds (matches with up to 4 mismatches in 35 nt); the user's own tracks (mytracks.py): 50 MB and
1,000,000 intervals a file (`SNPPORTAL_MAX_TRACK_MB`, `SNPPORTAL_MAX_TRACK_ROWS`; G agreed, 2026-11-15), 500 MB
unpacked for a gzipped file (`SNPPORTAL_MAX_TRACK_UNPACKED_MB`), 20 tracks a user, 5,000 intervals drawn per track in a window, in at most 4 lanes.

## Data safety
- Uploaded files are deleted right after scoring; results are deleted on 'Delete now', and on a server after
  `SNPPORTAL_KEEP_HOURS` (30 days: G, 2026-11-26, "for now, for a month"). Locally (`SNPPORTAL_LOCAL`) nothing expires.
- A user's own BED tracks (mytracks.py) follow the same rules: the upload is deleted once converted, a track is
  private to the browser that added it on a server (a signed cookie), filters only the results its owner used it on,
  expires with the results, and its names are never logged.
- Job folders 0700, files 0600. Never log SNP contents or file names (log `job_ref`, counts, timings).
- Never put breeder data in tests or fixtures. Synthetic files have SYNTHETIC in the name and are labelled in the UI.

## Commands
```bash
salmo-snp serve                   # as users run it (snpportal/serve.py), with the data of ../tools/get_data.sh
salmo-snp serve --release ../snpdata/release/dev   # or a release you built; the environment: ../AGENTS.md
python manage.py runserver        # with autoreload: needs a release (SNPSCORE_RELEASE or ../snpdata/release/dev)
python -m pytest -q tests         # snpportal.lib
SNPPORTAL_WORKERS=0 python manage.py test snpportal --parallel   # the pages, jobs run inline; a class per core
python manage.py snpportal_cleanup
python manage.py screenshots /snp/ /snp/known-loci/ --out shots   # full-page PNGs of a running portal's pages
```
