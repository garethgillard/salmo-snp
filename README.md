# salmo-snp

Which of your Atlantic salmon SNPs are likely to matter? salmo-snp scores SNPs (assembly Ssal_v3.1) against public
functional data: open chromatin and active regulatory elements in 27 AQUA-FAANG tissues and stages, protein-coding
changes, conserved sequence, TF motifs and published associations. Each SNP gets a tier from 1 (strongest evidence)
to 4 (none found), with the evidence behind it. The portal also shows each SNP's evidence card and a locus browser,
fine-maps GWAS summary statistics with a functional prior, and designs marker panels with vendor-ready files.
Rainbow trout (USDA_OmykA_1.1, the assembly of the AQUA-FAANG trout data) is a second species, with its own data
release and 19 AQUA-FAANG conditions (17 up to trout-2026-11-24, before head kidney after PBS and Vibrio); a
species bar at the top right of the portal switches between the two.

The public site is being set up on salmobase (https://salmobase.org/snp/); for your own lists, run it on your own
computer (below).

## Run it on your own computer

The portal runs on your own computer, so confidential SNP lists (breeding companies' included) never leave it. Install
it with Python or with Docker: both run the same portal on the same data, so they give the same scores.

### With Python

You need Python 3.11 or newer (3.12 recommended), git, and about 2.5 GB of disk. Linux is tested on every change,
macOS and Windows weekly and whenever the install changes.

**1. Install it**, once, in a new environment. Copy the three lines for your computer:

macOS or Linux:
```bash
python3 -m venv ~/salmo-snp-env
source ~/salmo-snp-env/bin/activate
pip install "git+https://github.com/garethgillard/salmo-snp@v0.2.0"
```

Windows (Command Prompt):
```bat
py -m venv %USERPROFILE%\salmo-snp-env
%USERPROFILE%\salmo-snp-env\Scripts\activate
pip install "git+https://github.com/garethgillard/salmo-snp@v0.2.0"
```

With conda instead (conda-forge: Anaconda's default channel needs a paid licence at larger organisations):
```bash
conda create -y -n salmo-snp -c conda-forge --override-channels python=3.12 git
conda activate salmo-snp
pip install "git+https://github.com/garethgillard/salmo-snp@v0.2.0"
```

**2. Get the data**, once: about 1.7 GB from salmobase, every file checked against its sha256.
```bash
salmo-snp download
```

**3. Start it**, then open http://127.0.0.1:8000/snp/ in your browser (only this computer can reach it; Ctrl-C
stops it).
```bash
salmo-snp serve
```

Next time: open a terminal, activate the environment (the second line of step 1), and run `salmo-snp serve`.

**Optional: predictions.** For the SNP card's 'Predict with ChromBPNet' (what each allele is predicted to do to open
chromatin, by the 14 models of six tissues, head kidney after three treatments and five embryo stages), add two
packages:
```bash
pip install numpy onnxruntime
```
The models' files (about 130 MB a model, 1.8 GB for all 14) are fetched from salmobase the first time a SNP is
predicted.

### With Docker

You need Docker (Docker Desktop on macOS and Windows) and about 4 GB of disk. One command fetches the image and
starts the portal, the predictions included:
```bash
docker run -d --name salmo-snp -p 127.0.0.1:8000:8000 -v salmo-snp:/data ghcr.io/garethgillard/salmo-snp:0.2.0 salmo-snp-server local
```
The first start downloads the data into the volume `salmo-snp` (about 1.7 GB, every file checked): a few minutes,
which `docker logs -f salmo-snp` shows. Then open http://127.0.0.1:8000/snp/. As with
Python, only this computer can reach it, your lists never leave it, and results stay in the volume until you delete
them.
- Stop it with `docker stop salmo-snp`, start it again with `docker start salmo-snp`.
- Rainbow trout too: add `-e SALMO_SNP_SPECIES=all` to the `docker run` line.
- A newer version: `docker rm -f salmo-snp`, then the same `docker run` line with the new version (the volume keeps
  the data and your results).
- Without internet: download `salmo-snp-0.2.0.docker.tar.gz` and its `.sha256` from the GitHub Release v0.2.0
  elsewhere, then load it with `sha256sum -c salmo-snp-0.2.0.docker.tar.gz.sha256 && docker load -i
  salmo-snp-0.2.0.docker.tar.gz`, and give the container a copy of the published data folder:
  `-e SALMO_SNP_DATA_URL=/copy -v <the copy>:/copy:ro`.
- On a cluster without Docker, use the Python install.

### More on the Python install
- **The install** is one package, salmo-snp, with the portal and snpscore (the command-line scorer). `@v0.2.0`
  installs this version; without it pip takes the newest code on main. To get exactly the versions 0.2.0 was checked
  with, add its GitHub Release's `constraints.txt`: `pip install -c constraints.txt
  "git+https://github.com/garethgillard/salmo-snp@v0.2.0"`. `salmo-snp info` and every exported file name the
  versions in use.
- **The data**: `salmo-snp download` fetches the release this version of salmo-snp expects (`salmo-snp info` names
  it), its genome and its public pool. In a clone of the repository, `bash tools/get_data.sh` does the same.
  `--from <folder>` reads a copy of the published folder on a disk or a share instead, for computers without
  internet. A later release downloads faster: the files that did not change since a release you have (most of them)
  are copied from it, and checked the same.
- **Rainbow trout** (USDA_OmykA_1.1) is a second release, `rainbow_trout-USDA_OmykA_1.1-2026-11-26`: `salmo-snp
  download --species rainbow_trout` (or `--species all` for both). With both installed, the species bar at the top
  right of every page picks the species new lists are scored against; results keep the species they were scored for.
- **Using it**: the Score page has examples to try; Help lists the input formats (VCF, tables, PLINK, chip manifests,
  rs IDs, GWAS summary statistics) and the guided tour shows the rest.
- **Where things are kept**: one data folder, shown by `salmo-snp info`: `~/Library/Application Support/salmo-snp`
  (macOS), `~/.local/share/salmo-snp` (Linux) or `%LOCALAPPDATA%\salmo-snp` (Windows); set `SALMO_SNP_HOME` to use
  another. It holds `releases/`, `genome/` and `results/` (and `models/`, once a card has run a model). Results stay
  until you delete them (Delete in the portal, or remove the folder). With Docker it is the volume `salmo-snp`.
- **What leaves your computer**: nothing you upload or score. The portal fetches public data only: AQUA-FAANG signal
  and chromatin tracks and the ChromBPNet models' base contributions for the region you view in the locus browser
  (from salmobase). With `--no-genome`, sequence checks also read the genome from salmobase, near your SNPs'
  positions; the default download avoids that. The details are under "What is stored, and what goes over the
  network" below.
- **Scripts and pipelines**: `snpscore annotate my_snps.vcf --release <release folder> -o out.tsv` scores without the
  portal (`snpscore -h`; the release folder is the one `salmo-snp info` lists). It comes with salmo-snp; to install
  it alone, `pip install "git+https://github.com/garethgillard/salmo-snp@v0.2.0#subdirectory=snpscore"`.
- **Updating**: in the activated environment, `pip install --force-reinstall
  "git+https://github.com/garethgillard/salmo-snp@v<the new version>"`. Installed before 2026-11-29, as two packages?
  Run `pip uninstall -y salmo-snp snpscore` first. When the new version expects a newer release, `salmo-snp serve` says
  so and uses the old one until you get the new one as in step 2 (the genome is kept if it hasn't changed).
- **Removing**: delete the environment (the `salmo-snp-env` folder, or `conda env remove -n salmo-snp`), then the
  data folder.

### What is stored, and what goes over the network
For a company's IT or security review (draft: the wording is to be approved).

**Stored, all as plain files in the data folder** (`salmo-snp info` shows where). There is no database, and nothing
expires: everything stays until you delete it.
- `releases/` and `genome/`: the public annotation data and the Ssal_v3.1 genome.
- `results/<id>/`, one folder per scored list:
  - your SNPs with their annotations, including the other columns of your file;
  - the upload check, with the rejected rows and their positions;
  - for GWAS lists, the summary statistics;
  - any chip you compared against, the panels you designed, and the file's name as the list's label.
- `results/panel-<id>/`: your Design panel.
- `projects/<name>/`: the design projects you saved, one folder per version (the panel's SNPs, its chip and a note).
- `tracks/<id>/`: your own BED tracks for the Locus browser (their intervals, names and colours; the uploaded file is
  not kept).
- `secret_key`: signs the portal's cookies.
- On macOS and Linux the folders are readable only by your user account (0700, files 0600); on Windows, by your
  profile's permissions. Disk encryption (FileVault, BitLocker, LUKS) protects them like any other work file.
- The uploaded file itself is deleted as soon as it has been scored. From a VCF only CHROM, POS, ID, REF and ALT are
  read, so genotypes are never stored.
- Temporary files, such as DuckDB's working files and exports being prepared, go in the results folder and are removed
  when done.
- The terminal running `salmo-snp serve` logs event names, counts and timings, never SNPs or file names.
- Your browser keeps cookies for the form protection, the results it opened, your Design panel, the species and your
  choice of chromatin colours.

**Network requests the portal makes**
- `salmo-snp download`: the release and the genome, from the address you give.
- The locus browser: public AQUA-FAANG signal and chromatin tracks, and the ChromBPNet models' base contributions,
  for the region on screen, read from salmobase.org.
  Requests name the public track files and a region of the genome (on a fixed grid of tiles), never your SNPs or
  your file. So salmobase's server logs could show which regions were viewed: don't open the locus browser on a region
  that is itself confidential.
- Only if the genome was not downloaded (`--no-genome`): sequence checks read the genome from salmobase near your
  SNPs' positions.
- The SNP card's Predict button (with the optional packages, or in the Docker image): the models' files, once, from
  salmobase.org.
  The model then runs on your computer; the SNP is not sent anywhere.
- Nothing else. Pages and their scripts are served by the portal itself, and links to Ensembl, salmobase or papers are
  only followed when you click them, without telling those sites which page you came from.

**Deleting**: Delete on a result or a track, or Clear on the Design panel, removes that folder. Removing the data folder removes
everything.

**Sharing**: what you export (tables, vendor files, the zip bundle, the printed report) contains your SNPs. Each file
says which release and rules made it.

### If something goes wrong
- `salmo-snp serve` says there is no release: step 2 hasn't been done for this data folder (`salmo-snp info`).
- The port is taken: `salmo-snp serve --port 8001` (Docker: `-p 127.0.0.1:8001:8000`, then
  http://127.0.0.1:8001/snp/).
- Certificate errors (old Python builds, or a network that inspects HTTPS): point Python at your CA bundle, e.g.
  `SSL_CERT_FILE=/path/to/ca.pem salmo-snp serve` (downloads and the locus browser's public tracks both read it).
- Without internet everything works except the locus browser's signal and base contribution rows, which come from
  salmobase and show as unavailable, and a Predict that has not fetched the models' files yet.

## The repository

| Folder | What it does |
|---|---|
| [`snpdata/`](snpdata) | Collects the public sources and builds the annotation release, served as static files (`snpdata`) |
| [`snpscore/`](snpscore) | Scores a SNP list against a release: evidence and a tier per SNP (`snpscore`, Python) |
| [`snpportal/`](snpportal) | The web portal: upload, results, evidence cards, locus browser, GWAS and marker-panel tools (Django; the `salmo-snp` package) |

The public site on salmobase (being set up) runs the same Docker image. For developers and their AI assistants:
[AGENTS.md](AGENTS.md) (the plan, the rules and how to run the checks) and [docs/TRACKER.md](docs/TRACKER.md)
(what's next).

## Licence

Copyright Norwegian University of Life Sciences (NMBU); author and maintainer Gareth Gillard.
[PolyForm Noncommercial 1.0.0](LICENSE): free for research, teaching and other noncommercial use, including by
universities, public research institutes and government bodies. Commercial use (for example by breeding companies)
needs NMBU's permission; contact Gareth Gillard. Permission is given by email, for the versions up to and including
the one it names (`salmo-snp info` shows which version you have), for internal use only: no redistribution, no
warranty, otherwise on the licence's terms; later versions need a new permission, and NMBU may end one with notice.
The data in a release keep their sources' licences (listed in `snpdata/layers.yaml`); a permission covers only the
software. Contributions are welcome by pull request: see [CONTRIBUTING.md](CONTRIBUTING.md);
contributors accept the [Contributor License Agreement](CLA.md), which keeps their copyright and gives NMBU a licence
to their work. [docs/LICENSING.md](docs/LICENSING.md) sums up all of it, third-party data and software included.
