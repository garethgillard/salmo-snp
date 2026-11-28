"""Saved design projects (projects.py, ROADMAP I7) on a local install: save the Design panel as versions, compare two,
download one, export and import a project, open a version in the Design panel; and no projects on a server."""
import io
import logging
import tempfile
from pathlib import Path
from unittest import mock, skipUnless

from django.test import SimpleTestCase, override_settings
from django.urls import reverse

import snpdata
import snpscore

from . import jobs

SNPSCORE = Path(__file__).resolve().parents[2] / "snpscore"
DATA = SNPSCORE.parent / "snpdata"
FIXTURE = DATA / "tests" / "fixture"


@skipUnless(FIXTURE.exists(), "needs snpdata/ next to snpportal/")
class ProjectsTest(SimpleTestCase):
    def test_versions_diff_export_import_open(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            snpdata.build(DATA / "layers.yaml", FIXTURE, tmp / "release")
            with override_settings(SNPSCORE_RELEASE=str(tmp / "release"), SNPPORTAL_RESULTS_DIR=str(tmp / "results"),
                                   SNPPORTAL_PROJECTS_DIR=str(tmp / "projects"), SNPPORTAL_WORKERS=0, SNPPORTAL_LOCAL=True):
                logging.disable(logging.WARNING)
                try:
                    self.flow(tmp)
                finally:
                    logging.disable(logging.NOTSET)

    def flow(self, tmp):
        paste = "25 28996360 C T\n25 28998410 C G\n26 15000000\n"
        url = self.client.post(reverse("snpportal:upload"), {"paste": paste}).url.split("?")[0]
        key = url.rstrip("/").split("/")[-1]
        self.client.post(reverse("snpportal:panel_add", args=[key]))
        # I9: the user's own population, from (SYNTHETIC) genotypes: counts only, the upload deleted
        vcf = io.BytesIO(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tf1\tf2\tf3\tf4\n"
                         b"25\t28996360\t.\tC\tT\t.\t.\t.\tGT\t0/0\t0/1\t1/1\t./.\n")
        vcf.name = "broodstock_SYNTHETIC.vcf"
        self.client.post(reverse("snpportal:panel_change"), {"population": vcf, "population_name": "Broodstock 2025"})
        shown = self.client.get(reverse("snpportal:design_panel")).content.decode()
        self.assertIn("MAF (Broodstock 2025)", shown)
        self.assertIn("Your population: 3 fish, call rate 0.75", shown)  # the vgll3 SNP's tooltip
        left = [p.name for p in (tmp / "results").glob("panel-*/**/*") if p.is_file() and p.suffix not in (".parquet", ".json")]
        self.assertEqual(sorted(left), ["created", "weights.yaml"])  # the genotype file is gone: only the counts (Parquet)
        self.assertEqual([p.name for p in (tmp / "results").glob(".upload-*")], [])  # nor the upload handler's file
        # I10: the probe uniqueness check (the fixture genome), shown on the panel and kept with a saved version
        self.client.post(reverse("snpportal:panel_change"), {"uniqueness": "1"})
        shown = self.client.get(reverse("snpportal:design_panel")).content.decode()
        self.assertIn("<b>3</b><span>SNPs checked</span>", shown)
        self.assertIn(">Duplicate</th>", shown)
        self.assertIn("No SNP is flagged", shown)  # no threshold set yet
        save = reverse("snpportal:panel_save")
        self.assertEqual(self.client.post(save, {"name": "Smolt chip 2027", "note": "first draft"}).status_code, 302)
        self.client.post(reverse("snpportal:panel_change"), {"drop": "25:28998410:C:G"})
        self.client.post(save, {"name": "Smolt chip 2027", "note": "without Asn323Lys"})
        home = self.client.get(reverse("snpportal:upload")).content.decode()
        mine = home[home.index('id="panels-h"'):]  # Your panels on the Score page (G, 2026-11-28), its last section
        self.assertIn("Smolt chip 2027", mine)
        self.assertIn("<span>Atlantic salmon</span> &middot; 2 SNPs &middot; version 2", mine)
        self.assertIn('class="sp-mine-current"', mine)  # the panel open in the Design panel
        shown = self.client.get(reverse("snpportal:design_panel")).content.decode()
        self.assertIn('<h1 class="sp-res-title">Smolt chip 2027</h1>', shown)  # its name is the page's title
        self.assertIn("Version 2, saved", shown)
        self.client.post(reverse("snpportal:panel_change"), {"rename": "1", "label": "Smolt chip 2027b"})
        self.assertIn("Changed since version 2", self.client.get(reverse("snpportal:design_panel")).content.decode())
        self.client.post(save)  # the Save button: the next version of the same saved panel, under its new name
        self.assertEqual(sorted(p.name for p in (tmp / "projects" / "Smolt-chip-2027").glob("v*")), ["v1", "v2", "v3"])
        self.assertIn("Smolt chip 2027b", (tmp / "projects" / "Smolt-chip-2027" / "project.json").read_text())
        page = self.client.get(reverse("snpportal:projects"), {"project": "Smolt-chip-2027", "a": 1, "b": 2}).content.decode()
        self.assertIn("first draft", page)
        self.assertIn("without Asn323Lys", page)
        self.assertIn("0 SNPs added, 1 removed", page)
        self.assertIn("25:28,998,410", page)  # the SNP dropped by hand, listed as removed
        # I12: the design report of version 2, and of the working panel
        report = self.client.get(reverse("snpportal:project_report", args=["Smolt-chip-2027", 2])).content.decode()
        self.assertIn("Smolt chip 2027b, version 2", report)  # the saved panel's name now (renamed before version 3)
        self.assertIn("Before ordering", report)
        self.assertIn("<b>2</b><span>SNPs</span>", report)  # as meta.json and panel.parquet hold
        self.assertIn("Since version 1: 0 SNPs added,\n      1 removed.", report)
        self.assertIn("Broodstock 2025: mean call rate 0.75", report)
        self.assertIn("Markers per chromosome", report)
        self.assertIn("SNPs checked against their Ss4R duplicate region", report)
        self.assertTrue((tmp / "projects" / "Smolt-chip-2027" / "v2" / "uniqueness.parquet").exists())
        self.assertIn("Release ", report)
        working = self.client.get(reverse("snpportal:panel_report"))
        self.assertContains(working, "Panel SNPs along the genome")
        self.assertEqual(self.client.get(reverse("snpportal:project_report", args=["Smolt-chip-2027", 9])).status_code, 404)
        tsv = b"".join(self.client.get(reverse("snpportal:project_download", args=["Smolt-chip-2027", 2])).streaming_content).decode()
        self.assertTrue(tsv.startswith("#"))  # provenance lines
        self.assertIn("28996360", tsv)
        self.assertNotIn("28998410", tsv)
        self.rules_kept(tmp, key, tsv)
        zipped = b"".join(self.client.get(reverse("snpportal:project_export", args=["Smolt-chip-2027"])).streaming_content)
        f = io.BytesIO(zipped)
        f.name = "project.zip"
        self.client.post(reverse("snpportal:project_import"), {"project": f})
        self.assertTrue((tmp / "projects" / "Smolt-chip-2027-2" / "v2" / "panel.parquet").exists())
        self.assertTrue((tmp / "projects" / "Smolt-chip-2027-2" / "v2" / "populations" / "broodstock_2025.parquet").exists())
        self.client.post(reverse("snpportal:project_delete", args=["Smolt-chip-2027-2"]))  # Delete, on Your panels
        self.assertFalse((tmp / "projects" / "Smolt-chip-2027-2").exists())
        bad = io.BytesIO(b"not a zip")
        bad.name = "x.zip"
        self.assertIn("not a panel", self.client.post(reverse("snpportal:project_import"), {"project": bad}, follow=True).content.decode())
        self.client.post(reverse("snpportal:project_open", args=["Smolt-chip-2027", 1]))
        panel = self.client.get(reverse("snpportal:design_panel")).content.decode()
        self.assertIn("Smolt chip 2027b, version 1", panel)  # the version is the working panel's one source (the saved panel's name now)
        self.assertIn("<strong>3</strong> SNPs in the panel", panel)  # version 1: all three, the dropped one too
        renamed = self.client.post(reverse("snpportal:project_rename", args=["Smolt-chip-2027"]), {"label": " Smolt  chip 2028 "})
        self.assertEqual(renamed["Location"], reverse("snpportal:upload"))  # Rename, on Your panels (G, 2026-11-28)
        self.assertIn('"Smolt chip 2028"', (tmp / "projects" / "Smolt-chip-2027" / "project.json").read_text())
        self.assertIn('<h1 class="sp-res-title">Smolt chip 2028</h1>', self.client.get(reverse("snpportal:design_panel")).content.decode())
        self.assertIn('data-rename="Rename this panel"', self.client.get(reverse("snpportal:upload")).content.decode())
        self.assertEqual(self.client.get(reverse("snpportal:projects"), {"project": "../etc"}).status_code, 200)  # ignored
        self.client.post(reverse("snpportal:panel_change"), {"new": "1"})  # New: an empty panel, the saved ones kept
        fresh = self.client.get(reverse("snpportal:design_panel")).content.decode()
        self.assertIn("Your panel is empty", fresh)
        self.assertRegex(fresh, r'<h1 class="sp-res-title">Designed panel \d{4}-\d\d-\d\d \d\d:\d\d</h1>')  # its default name (G)
        back = self.client.post(reverse("snpportal:panel_change"), {"rename": "1", "label": "Gill chip", "next": "score"})
        self.assertEqual(back["Location"], reverse("snpportal:upload"))  # renamed from Your panels: back to the Score page
        self.assertTrue((tmp / "projects" / "Smolt-chip-2027" / "v3").exists())
        with override_settings(SNPPORTAL_LOCAL=False):
            self.assertEqual(self.client.get(reverse("snpportal:projects")).status_code, 404)  # a server keeps no projects
            self.assertIn("saving panels needs the portal on your own computer", self.client.get(reverse("snpportal:upload")).content.decode())

    def rules_kept(self, tmp, key, tsv):
        """S7: a panel and its saved versions keep the rules their tiers were made with: after the rules in use change,
        a version downloads with its stored tiers (not tiered again) and names its own rules, and a list scored with
        the new rules is refused by the panel that holds the old ones."""
        sha = jobs.rules_sha256(tmp / "results" / key)
        v2 = tmp / "projects" / "Smolt-chip-2027" / "v2"
        self.assertEqual(jobs.read_json(v2 / "meta.json")["weights_sha256"], sha)
        self.assertEqual(jobs.rules_sha256(v2), sha)
        self.assertIn(f"weights sha256 {sha}", tsv)

        def tiers(text):
            rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
            return [r[rows[0].index("tier")] for r in rows[1:]]
        edited = tmp / "edited_weights.yaml"
        edited.write_text(snpscore.score.WEIGHTS.read_text().replace("  active: 3", "  active: 0")
                          .replace("  coding: 3", "  coding: 0").replace("  splice: 3", "  splice: 0"))
        with mock.patch.object(snpscore.score, "WEIGHTS", edited):
            again = b"".join(self.client.get(reverse("snpportal:project_download", args=["Smolt-chip-2027", 2])).streaming_content).decode()
            self.assertEqual(tiers(again), tiers(tsv))  # the stored tiers, though the rules in use would tier them otherwise
            self.assertIn(f"weights sha256 {sha}", again)
            url = self.client.post(reverse("snpportal:upload"), {"paste": "25 28996360 C T\n"}).url.split("?")[0]
            other = url.rstrip("/").split("/")[-1]
            self.assertNotEqual(jobs.rules_sha256(tmp / "results" / other), sha)
            self.assertIn("panel_error=rules", self.client.post(reverse("snpportal:panel_add", args=[other])).url)
            refused = self.client.get(url, {"tab": "export", "panel_error": "rules"}).content.decode()  # said on the Export tab
            self.assertIn("scored with other tier rules", refused)
