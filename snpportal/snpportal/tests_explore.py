"""Explore without an upload (P5.1-P5.4) on a release built from snpscore's fixture: the search resolver and
suggestions, gene pages with candidates (with and without a pool), candidate jobs from genes and intervals, the
known-loci page, and the Help pages generated from the release."""
import hashlib
import json
import logging
import os
import shutil
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest import mock, skipUnless

from django.test import SimpleTestCase, override_settings
from django.urls import reverse

import snpdata
import snpscore

from . import about, explore, jobs, locus_svg, palette, search

SNPSCORE = Path(__file__).resolve().parents[2] / "snpscore"
DATA = SNPSCORE.parent / "snpdata"  # layers.yaml, the fixture, prep/, the catalogue, data/ and release/
FIXTURE = DATA / "tests" / "fixture"
VGLL3, VGLL3_CHR21 = "ENSSSAG00000053708", "ENSSSAG00000099564"


@skipUnless(FIXTURE.exists(), "needs snpscore/ next to snpportal/")
class ExploreTest(SimpleTestCase):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.tmp = tempfile.TemporaryDirectory()
        cls.release = Path(cls.tmp.name).resolve() / "release"
        if os.environ.get("SNPPORTAL_TEST_RELEASE"):
            shutil.copytree(os.environ["SNPPORTAL_TEST_RELEASE"], cls.release)
        else:
            snpdata.build(DATA / "layers.yaml", FIXTURE, cls.release)
        shutil.rmtree(cls.release / "pool", ignore_errors=True)  # the pool is tested on a copy below
        cls.override = override_settings(SNPSCORE_RELEASE=str(cls.release), SNPPORTAL_RESULTS_DIR=str(Path(cls.tmp.name) / "results"),
                                          SNPPORTAL_WORKERS=0)
        cls.override.enable()
        logging.disable(logging.WARNING)  # job log lines

    @classmethod
    def tearDownClass(cls):
        logging.disable(logging.NOTSET)
        cls.override.disable()
        cls.tmp.cleanup()
        super().tearDownClass()

    def copy(self):
        """A copy of the test release to change, used with override_settings(SNPSCORE_RELEASE=...)."""
        folder = Path(tempfile.mkdtemp(dir=self.tmp.name)).resolve() / "release"
        shutil.copytree(self.release, folder)
        return folder

    def search(self, q):
        return self.client.get(reverse("snpportal:search"), {"q": q})

    def public_sites(self, release, windows):
        """Rows of public_af.parquet inside 1-based windows, counted independently of explore.py."""
        where = " OR ".join(f"(chrom = '{c}' AND \"end\" BETWEEN {a} AND {b})" for c, a, b in windows)
        return jobs.connect([release]).execute(f"SELECT count(*) FROM read_parquet('{release / 'public_af.parquet'}') WHERE {where}").fetchone()[0]

    def test_search_resolver(self):
        page = self.search("vgll3")  # the chr25 maturation copy (catalogue) and Ensembl's chr21 'vgll3'
        self.assertEqual(page.status_code, 200)
        self.assertContains(page, reverse("snpportal:gene", args=[VGLL3]))
        self.assertContains(page, reverse("snpportal:gene", args=[VGLL3_CHR21]))
        self.assertLess(page.content.decode().index(VGLL3), page.content.decode().index(VGLL3_CHR21))  # catalogue copy first
        self.assertContains(page, "Ss4R duplicate vgll3 (chr21)")  # which namesake is which
        self.assertContains(page, "Ss4R duplicate vgll3 (chr25)")
        both = self.client.get(reverse("snpportal:suggest"), {"q": "VGLL3"})  # human ortholog symbol: both salmon copies
        self.assertContains(both, VGLL3)
        self.assertContains(both, VGLL3_CHR21)
        for q in ("ssa25:28,990,000-29,000,000", "chr25:28.99-29.0Mb", "NC_059466.1:28990000-29000000", "25:29,000,000-28,990,000"):
            response = self.search(q)
            self.assertEqual(response.status_code, 302, q)
            self.assertIn("r=25%3A28990000-29000000", response.url, q)
            self.assertIn("chrom=25&start=28990000&end=29000000", response.url, q)
        for q in ("25:28996360", "NC_059466.1:28996360", "ssa25 28996360"):
            self.assertEqual(self.search(q).url, reverse("snpportal:variant", args=["25-28996360"]), q)
        self.assertEqual(self.search(VGLL3.lower()).url, reverse("snpportal:gene", args=[VGLL3]))
        self.assertContains(self.search("zzzz"), "Nothing matches")
        self.assertEqual(search.region("chrUn:12"), None)

        # R6: rs IDs (the catalogue's, else EVA release 9 through snpscore.rsid) and NCBI LOC symbols
        self.assertEqual(self.search("rs3108342415").url, reverse("snpportal:variant", args=["9-23839717-C-T"]))
        self.assertEqual(self.search("RS863231655").url, reverse("snpportal:variant", args=["26-15391479-C-G"]))
        self.assertContains(self.search("rs1"), "EVA release 9")
        self.assertContains(self.client.get(reverse("snpportal:suggest"), {"q": "rs863239503"}), "ICSASG_v2 9:25,753,517")
        for q in ("ICSASG_v2 25:28656101", "v2 ssa25:28,656,101", "CM003303.1:28656101"):  # ICSASG_v2 via the rs table
            self.assertEqual(self.search(q).url, reverse("snpportal:variant", args=["25-28996360-C-T"]), q)
        self.assertContains(self.search("ICSASG_v2 25:1"), "No EVA release 9 rs ID sits at this")
        self.assertIsNone(search.v2_position("25:28656101"))  # without the prefix a position is Ssal_v3.1
        self.assertEqual(self.search("LOC100195380").url, reverse("snpportal:gene", args=["ENSSSAG00000106352"]))
        self.assertContains(self.search("LOC999"), "LOC symbols are found only")

        many = self.client.get(reverse("snpportal:suggest"), {"q": "cadherin"})  # descriptions
        self.assertLessEqual(many.content.decode().count("<li"), 10)
        self.assertGreater(many.content.decode().count("<li"), 1)
        self.assertIn("resolve;dur=", many["Server-Timing"])
        self.assertEqual(len(search.resolve("c", limit=10)), 10)

    def test_landing_and_known_loci(self):
        landing = self.client.get(reverse("snpportal:upload"))  # the home page is the Score page
        counts = explore.catalogue_counts()  # the one count helper: Known loci header and intro agree
        self.assertContains(landing, 'aria-label="Your data"')
        self.assertNotContains(landing, "published entries")  # known loci: top nav and Score's example
        self.assertContains(landing, f'New here? <a href="{reverse("snpportal:tour")}">Take the guided tour</a>')  # a quiet link
        self.assertNotContains(landing, "<img")  # no screenshot of the interface on the home page
        score = self.client.get(reverse("snpportal:upload"), {"input": "regions"})  # genes or regions: a tab on Score
        self.assertContains(score, f'action="{reverse("snpportal:candidates")}"')
        self.assertContains(score, 'class="tab-pane active" id="pane-regions"')
        self.assertContains(self.client.get(reverse("snpportal:about_data")), "27 chromatin conditions")  # release facts
        page = self.client.get(reverse("snpportal:known_loci"))
        self.assertContains(page, "https://doi.org/10.1038/nature16062")
        self.assertContains(page, "T (Met54) = early maturation (1SW)")  # evidence and effect in one cell
        self.assertNotContains(page, "published entries")  # no summary line (G, 2026-11-28)
        self.assertContains(page, '<a class="sp-kl-up" href="#top">&uarr; Top</a>', html=False)
        self.assertContains(page, "Locus browser</a>", html=False)  # a quiet button under each locus
        self.assertContains(page, "&amp;mark=28996360", html=False)  # the browser names the SNP's own base on its ruler
        self.assertGreater(counts["entries"], 0)
        self.assertNotContains(page, "known_loci.tsv")
        self.assertContains(page, "Ss4R duplicate</abbr>", html=False)  # a column, from the AQUA-FAANG salmon-trout clades
        self.assertContains(page, f'href="{reverse("snpportal:gene", args=[VGLL3_CHR21])}" title="{VGLL3_CHR21}">vgll3</a> (chr21)', html=False)
        self.assertNotContains(page, 'id="ohnologs"')
        for trait in ("age_at_maturity", "pd_resistance", "flesh_colour"):  # one document: the SNPs by trait, in the contents
            self.assertContains(page, f'href="#snps-{trait}"', html=False)
            self.assertContains(page, f'id="snps-{trait}"', html=False)
        html = page.content.decode()
        self.assertIn('href="#svs"', html)  # then the structural variants and the gene regions, each one table
        self.assertIn('href="#regions"', html)
        self.assertLess(html.index('id="snps"'), html.index('id="svs"'))
        self.assertIn(">inversion</td>", html)  # SVTYPE in words
        self.assertNotIn("tab-pane", html)  # no tabs: the browser's Find and print see every entry
        self.assertContains(page, 'sp-ev sp-ev-missense" title="missense (candidate causal)"')
        self.assertContains(page, ">suggestive</span>")  # sea lice rows
        self.assertContains(page, "a cdh1 knockout had no major effect")  # each row's caveat stays visible
        self.assertContains(page, "ICSASG_v2 position: <span class=\"sp-mono\">25:28656101</span>", html=False)  # in Notes
        self.assertContains(page, f'{reverse("snpportal:search")}?q=rs863754587')
        self.assertContains(page, "https://salmobase.org/genes/id/ENSSSAG00000053708?assembly=Ssal_v3.1")

        release = self.copy()  # a QTL interval row is under review
        path = release / "catalog" / "known_loci.tsv"
        lines = path.read_text().splitlines()
        header = lines[0].split("\t") + ["type", "start", "end"]
        row = {"chrom": "26", "id": "SYNTHETIC_qtl", "locus": "SYNTHETIC test interval", "trait": "age_at_maturity",
               "evidence": "qtl", "type": "qtl_interval", "start": "14500000", "end": "15000000"}
        lines = ["\t".join(header)] + [line + "\t\t\t" for line in lines[1:]] + ["\t".join(row.get(h, "") for h in header)]
        path.write_text("\n".join(lines) + "\n")
        with override_settings(SNPSCORE_RELEASE=str(release)):
            page = self.client.get(reverse("snpportal:known_loci")).content.decode()
        row = page[page.index("SYNTHETIC test interval"):]
        self.assertIn("under review", row[:600])
        self.assertIn("r=26%3A14500000-15000000", row)

    def test_gene_page(self):
        url = reverse("snpportal:gene", args=[VGLL3])
        page = self.client.get(url)
        self.assertContains(page, "<h1>vgll3", html=False)  # catalogue name; unnamed in Ensembl
        self.assertContains(page, "VGLL3")
        self.assertContains(page, 'id="fig-expression"')
        self.assertEqual(page.content.decode().count('<td class="sp-nowrap"><a href="/snp/variant/'), explore.SHOW_FIRST)  # the 10 best
        self.assertContains(page, "&amp;all=1#candidates", html=False)  # then 'Show all'
        self.assertContains(self.client.get(url, {"all": "1"}), reverse("snpportal:variant", args=["25-28996360"]))  # Met54Thr is public
        self.assertEqual(page.content.decode().count('class="text-nowrap" title='), 27)  # 27 condition columns, in a closed section
        self.assertContains(page, '<details class="sp-more" id="elements">', html=False)
        self.assertContains(page, 'id="ohnolog"')  # its Ss4R duplicate, from the ss4r layer
        self.assertContains(page, f'href="{reverse("snpportal:gene", args=[VGLL3_CHR21])}" title="{VGLL3_CHR21}">vgll3</a> (chr21)', html=False)
        self.assertNotContains(page, "Score an interval")
        self.assertNotContains(page, "come later")
        self.assertContains(page, "hx-get=\"" + reverse("snpportal:locus_svg"))
        self.assertContains(page, "Score these")
        svg = self.client.get(url, {"download": "expression.svg"})
        self.assertEqual(ET.fromstring(svg.content).get("role"), "img")
        self.assertNotIn(b"var(--", svg.content)

        tsv = self.client.get(url, {"download": "candidates.tsv", "trait": "maturation"}).content.decode().splitlines()
        comments = [line for line in tsv if line.startswith("#")]
        self.assertIn("PROVISIONAL", "\n".join(comments))
        self.assertTrue(tsv[len(comments)].startswith("chrom\tpos\t"))
        window = ("25", 28995075 - explore.FLANK, 28999268 + explore.FLANK)
        self.assertEqual(len(tsv) - len(comments) - 1, self.public_sites(self.release, [window]))
        plain = self.client.get(url, {"download": "candidates.tsv", "plain": "1"}).content.decode()
        self.assertTrue(plain.startswith("chrom\t"))
        tiers = [int(line.split("\t")[plain.splitlines()[0].split("\t").index("tier")]) for line in plain.splitlines()[1:]]
        self.assertEqual(tiers, sorted(tiers))  # sorted by tier by default
        self.assertEqual(self.client.get(url, {"sort": "maf", "flank": "10000", "trait": "nope"}).status_code, 200)
        self.assertEqual(self.client.get(reverse("snpportal:gene", args=["ENSSSAG0"])).status_code, 404)

    def test_candidate_jobs(self):
        text = f"{VGLL3}\n26:14.5-15Mb"
        response = self.client.post(reverse("snpportal:candidates"), {"targets": text, "flank": "50000", "trait": "maturation"})
        self.assertEqual(response.status_code, 302)
        self.assertNotIn("trait=", response.url)  # a posted trait is ignored: tiers always count all conditions
        job = jobs.read(response.url.split("/")[-2])
        windows = [("25", 28995075 - 50000, 28999268 + 50000), ("26", 14_500_000, 15_000_000)]
        self.assertEqual((job["state"], job["input_kind"]), ("done", "from_rows"))
        self.assertEqual(job["n_rows"], self.public_sites(self.release, windows))
        self.assertEqual(self.client.get(response.url).status_code, 200)  # 'Score these' lands on a results page
        named = self.client.post(reverse("snpportal:candidates"), {"targets": "vgll3"})  # two copies: the known-loci one (chr25)
        self.assertIn("chr25, the known-loci gene", jobs.read(named.url.split("/")[-2])["label"])
        secret = self.client.post(reverse("snpportal:candidates"), {"targets": "MYSECRET_REGION\n25:" + "9" * 400})
        self.assertEqual((secret.status_code, secret["Cache-Control"]), (400, "no-store, private"))  # a long number: no 500
        for targets, message in [("nosuchgene", "is not a gene id"), ("", "at least one")]:
            response = self.client.post(reverse("snpportal:candidates"), {"targets": targets})
            self.assertContains(response, message, status_code=400)
            self.assertContains(response, 'class="tab-pane active" id="pane-regions"', status_code=400)  # Score's 'Genes or regions' tab
        self.assertEqual(self.client.get(reverse("snpportal:candidates")).status_code, 405)

    @skipUnless(hasattr(snpscore, "build_pool") or (SNPSCORE / "src" / "snpscore" / "pool.py").exists(), "needs snpscore.pool")
    def test_pool_gives_the_same_candidates(self):
        from snpscore.pool import build_pool
        window = [("25", 28995075 - explore.FLANK, 28999268 + explore.FLANK)]
        fresh = explore.candidates(window, "maturation")
        release = self.copy()
        build_pool(release, FIXTURE / "ALL_chrome_phased_filtered_HWE_1e6_biSNPs_MAF_0.01.sites.vcf.gz", threads=2, memory_limit="1GB")
        with override_settings(SNPSCORE_RELEASE=str(release)):
            pooled = explore.candidates(window, "maturation")
            page = self.client.get(reverse("snpportal:gene", args=[VGLL3]))
        self.assertEqual((fresh[2], pooled[2]), ("annotated now", "pool"))
        pick = lambda rows: [(r["pos"], r["ref"], r["alt"], r["tier"], r["tier_evidence"]) for r in rows]
        self.assertEqual(pick(fresh[0]), pick(pooled[0]))
        self.assertNotContains(page, "annotated now")
        self.assertContains(page, "504-fish reference panel (release pool)")
        with override_settings(SNPSCORE_RELEASE=str(release)):  # results with their own rules keep a public background
            import yaml
            mine = yaml.safe_load(snpscore.score.WEIGHTS.read_text())
            mine = {"weights": {**mine["weights"], "coding": 7}}
            url = self.client.post(reverse("snpportal:upload"), {"paste": "25 28996360 C T", "rules": json.dumps(mine)}).url.split("?")[0]
            d = jobs.folder(url.rstrip("/").split("/")[-1])
            own = jobs.read_json(jobs.own_background_file(jobs.rules_sha256(d)))
            self.assertEqual(own["weights_sha256"], jobs.rules_sha256(d))  # the pool tiered with the job's rules
            self.assertNotEqual(own["tiers"]["all"], jobs.read_json(release / "pool" / "background.json")["tiers"]["all"])
            overview = self.client.get(url).content.decode()
        self.assertIn("Public background:", overview)  # the gene-region bars' ticks
        self.assertIn("background share", overview)  # and the tiers' (the legend)
        self.assertNotIn("The public background is left out", overview)

    def test_about_pages(self):
        data = self.client.get(reverse("snpportal:about_data"))
        for layer in jobs.manifest()["layers"]:
            self.assertContains(data, f'id="layer-{layer["name"]}"')
            self.assertContains(data, layer["sha256"][:12])
        self.assertContains(data, 'id="samples"')
        self.assertContains(data, "Bertolotti et al. 2020")  # public_af's population (R1)
        self.assertContains(data, 'id="cite"')  # R8: citation block and ENA projects
        self.assertContains(data, "https://doi.org/10.1038/s41559-026-03171-6")  # the AQUA-FAANG paper (the preprint until 2026-11-24)
        self.assertContains(data, "https://www.ebi.ac.uk/ena/browser/view/PRJEB47409")
        self.assertContains(data, "rsid.parquet")

        help_page = self.client.get(reverse("snpportal:help")).content.decode()  # Getting started
        for anchor in ("quick-start", "words", "glossary", "g-blacklist", "colours", "privacy"):  # the figures' colour key
            self.assertIn(f'id="{anchor}"', help_page)  # and the footer's privacy link land here
        self.assertIn('<span class="sp-sw st-Active_TSS">TSS</span>Active TSS', help_page)
        self.assertIn('<span class="sp-sw sp-assay-warn"></span>warn', help_page)
        files = self.client.get(reverse("snpportal:help_files")).content.decode()
        for anchor in ("formats", "format-plink", "format-illumina", "format-gwas", "header-aliases", "liftover", "search",
                       "exports"):  # links from Score, search, the upload check and the Export tab land here
            self.assertIn(f'id="{anchor}"', files)
        self.assertIn("mapinfo", files)
        self.assertIn('id="format-rsid"', files)  # rs-only uploads (R6)
        self.assertIn("unknown_rsid", files)
        self.assertIn("ssa25", files)
        self.assertIn("error 111", files)  # vendor rules moved here from the Export tab
        methods = self.client.get(reverse("snpportal:methods")).content.decode()  # How scores are made: the rules
        for anchor in ("state-Active_TSS", "term-active", "tiers", "presets", "states", "reading"):
            self.assertIn(f'id="{anchor}"', methods)
        self.assertIn("no evidence found (not evidence of no effect)", methods)
        self.assertIn("Methods text for a paper", data.content.decode())  # with how to cite
        # One Help (G, 2026-11-28): every page has the contents box with every Help page, the open one's sections
        # under it; the About button is gone, and the old addresses lead to the pages
        pages = [reverse(f"snpportal:{name}") for name, _ in about.HELP_PAGES]
        for page in (help_page, files, methods):
            self.assertIn('class="sp-help-nav"', page)
            for url in pages:
                self.assertIn(f'href="{url}"', page)
            self.assertNotIn(">About</span>", page)
        self.assertIn(f'<a href="{reverse("snpportal:methods")}" aria-current="page">How scores are made</a>', methods)
        self.assertIn('<li><a href="#tiers">Score bands</a></li>', methods)
        self.assertNotIn('href="#tiers"', help_page)
        for old, name in (("about/data/", "about_data"), ("about/methods/", "methods"), ("about/scoring/", "scoring"),
                          ("run-locally/", "run_locally")):
            moved = self.client.get(reverse("snpportal:upload") + old)
            self.assertEqual((moved.status_code, moved["Location"]), (301, reverse(f"snpportal:{name}")))
        scoring = self.client.get(reverse("snpportal:scoring")).content.decode()  # G, 2026-11-27: the scoring doc for users
        self.assertLess(scoring.index('id="test-data"'), scoring.index('id="evidence"'))  # the test data come first
        for term in ("active", "coding", "constrained", "motif", "pike", "chrombpnet"):  # each kind of evidence has a section
            self.assertIn(f'id="ev-{term}"', scoring)
        self.assertIn("Sinclair-Waters et al. 2020", scoring)
        self.assertIn("https://doi.org/10.1038/s41588-023-01529-1", scoring)  # its references link their DOIs
        self.assertIn(reverse("snpportal:scoring"), methods)  # reached from Methods, Help and every page's footer
        self.assertIn(reverse("snpportal:scoring"), help_page)

        release = self.copy()  # editing weights.yaml changes the tables; extra blocks are shown and badged
        weights = release / "edited_weights.yaml"
        text = snpscore.score.WEIGHTS.read_text().replace("active: 3", "active: 7").replace("provisional: [", "provisional: [assay, ")
        weights.write_text(text + "\nassay:\n  gc: [0.3, 0.7]\n  max_homopolymer: 6\n")
        (release / "benchmark.tsv").write_text("# SYNTHETIC test data written by tests_explore (seed 0): not real results\n"
                                               "feature\tpositives\tcontrols\tshare_pos\tshare_ctrl\tenrichment\n"
                                               "chromatin\t6\t60\t0.5\t0.1\t5.0\nregion\t6\t60\t0.0\t0.2\t0.0\n")
        with override_settings(SNPSCORE_RELEASE=str(release)), mock.patch.object(snpscore.score, "WEIGHTS", weights):
            edited = self.client.get(reverse("snpportal:methods")).content.decode()
            tsv = self.client.get(reverse("snpportal:methods"), {"download": "benchmark.tsv"}).content.decode()
            local = self.client.get(reverse("snpportal:run_locally"), {"trait": "maturation"})
        self.assertIn('<td class="sp-num">7</td>', edited)
        self.assertIn("Assay settings", edited)
        self.assertIn("0.3, 0.7", edited)
        self.assertLess(edited.index('id="settings"'), edited.index('id="block-assay"'))  # under the closed 'All settings'
        self.assertNotIn("sp-badge-prov", edited)  # one caveat line, no badges
        self.assertIn("Not yet validated against known causal variants (n = 6)", edited)
        self.assertTrue(tsv.startswith("# ") and "\nfeature\tpositives" in tsv)
        self.assertContains(local, "--trait all")  # snpscore names single tissues only
        self.assertContains(local, "-c conda-forge --override-channels python=3.12\n")  # Python 3.12 by name, whatever
        self.assertContains(local, "python3.12 -m venv ~/salmo-snp-env\n")  # python3 is (G's Mac: 3.9, G 2026-12-12)
        self.assertContains(local, "<pre class=\"sp-mono\">salmo-snp download\nsalmo-snp serve</pre>")
        self.assertContains(local, "https://salmobase.org/datafiles/datasets/salmo-snp")
        self.assertNotContains(local, "releases/download/data-")  # no GitHub Release steps any more
        version = snpscore.package_version()  # Python or Docker, this version's tag and image (G, 2026-12-11)
        self.assertContains(local, f"salmo-snp/archive/v{version}.zip\"")
        self.assertContains(local, f"ghcr.io/garethgillard/salmo-snp:{version} salmo-snp-server local")
        lines = sorted(f"{x['name']} {x.get('sha256')}\n" for x in jobs.release_info()["layers"])  # a self-built release:
        self.assertContains(local, hashlib.sha256("".join(lines).encode()).hexdigest())  # checked by its layers,
        self.assertNotContains(local, jobs.release_info()["sha256"])  # not by its manifest (build date, genome path)


    def test_viewer_palette_cookie(self):  # R8: a cookie picks the state palette per viewer (the locus browser's toggle)
        help_url = reverse("snpportal:help")
        try:
            page = self.client.get(help_url)
            self.assertContains(page, ".st-Active_TSS{background:#B2182B")
            switch = self.client.get(reverse("snpportal:state_palette"), {"name": "aquafaang"}, HTTP_REFERER=f"http://testserver{help_url}")
            self.assertEqual(switch.url, f"http://testserver{help_url}")
            self.assertEqual(switch.cookies[palette.COOKIE].value, "aquafaang")
            page = self.client.get(help_url)  # the client sends the cookie back
            self.assertContains(page, ".st-Active_TSS{background:#BF2026")
            self.assertIn(palette.STATE_PALETTES["aquafaang"]["Active_TSS"],  # figures too
                          locus_svg.chromatin_grid({"Brain_Immature_Female": "Active_TSS"}))
            away = self.client.get(reverse("snpportal:state_palette"), {"name": "nope"}, HTTP_REFERER="https://elsewhere.example/")
            self.assertEqual(away.url, reverse("snpportal:upload"))  # other sites' referers are not followed
            self.assertNotIn(palette.COOKIE + "=nope", str(away.cookies))
            self.client.cookies.pop(palette.COOKIE)
            self.assertContains(self.client.get(help_url), ".st-Active_TSS{background:#B2182B")
        finally:
            palette.choose(None)  # the test client runs requests in this thread

    async def test_viewer_palette_cookie_asgi(self):  # the same cookie under ASGI (Django 5 sends request_started in another context)
        self.async_client.cookies[palette.COOKIE] = "aquafaang"
        try:
            self.assertContains(await self.async_client.get(reverse("snpportal:help")), ".st-Active_TSS{background:#BF2026")
        finally:
            palette.choose(None)


@skipUnless(os.environ.get("SNPSCORE_DEV") and (DATA / "release" / "dev").exists(), "SNPSCORE_DEV=1 with release/dev")
class ExploreDevTest(SimpleTestCase):
    def test_timings(self):
        """P5.1: suggest/ timings on release/dev (reported, not asserted), and the gene page."""
        with override_settings(SNPSCORE_RELEASE=str((DATA / "release" / "dev").resolve())):
            times = {}
            for q in ("vgll3", "VGLL3", "six", "cadherin", "ENSSSAG0000005", "25:28996360"):
                self.client.get(reverse("snpportal:suggest"), {"q": q})
                t = time.time()
                response = self.client.get(reverse("snpportal:suggest"), {"q": q})
                times[q] = round(1000 * (time.time() - t))
                self.assertLessEqual(response.content.decode().count("<li"), 10)
            t = time.time()
            self.assertEqual(self.client.get(reverse("snpportal:gene", args=[VGLL3])).status_code, 200)
            print(f"\nsuggest ms {times}; gene page {time.time() - t:.2f} s")
