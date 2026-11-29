from django.urls import path
from django.views.generic import RedirectView

from . import about, association, browser, explore, health, locus, mytracks, panel, panel_report, predict, projects, report, rules, scoring, search, tools, views

app_name = "snpportal"
urlpatterns = [
    path("", views.score, name="upload"),  # the Score page is the home page
    path("current/", views.current, name="current"),
    path("panel/", panel.page, name="design_panel"),
    path("panel/change/", panel.change, name="panel_change"),
    path("panel/download/", panel.download, name="panel_download"),
    path("panel/upgrade/", panel.upgrade, name="panel_upgrade"),
    path("panel/report/", panel_report.report, name="panel_report"),
    path("panel/count/", panel.count, name="panel_count"),
    path("results/<uuid:key>/add-to-panel/", panel.add, name="panel_add"),
    path("results/<uuid:key>/rename/", views.rename, name="rename"),
    # saved design projects (local installs only): versions, diff, downloads, export and import
    path("panel/save/", projects.save_view, name="panel_save"),
    path("projects/", projects.page, name="projects"),
    path("projects/import/", projects.import_zip, name="project_import"),
    path("projects/<str:name>/export/", projects.export_zip, name="project_export"),
    path("projects/<str:name>/rename/", projects.rename_view, name="project_rename"),
    path("projects/<str:name>/delete/", projects.delete_view, name="project_delete"),
    path("projects/<str:name>/<int:n>/open/", projects.open_view, name="project_open"),
    path("projects/<str:name>/<int:n>/download/", projects.download, name="project_download"),
    path("projects/<str:name>/<int:n>/report/", panel_report.project_report, name="project_report"),
    # the user's own BED tracks: shown in the locus browser, a Table filter; never scored
    path("tracks/", mytracks.page, name="tracks"),
    path("tracks/add/", mytracks.add, name="track_add"),
    path("tracks/<uuid:track_id>/", mytracks.change, name="track_change"),
    path("search/", search.search, name="search"),
    path("search/suggest/", search.suggest, name="suggest"),
    path("tour/", explore.tour, name="tour"),
    path("locus/", browser.page, name="locus"),
    path("locus/assay/", browser.assay, name="locus_assay"),
    path("locus/svg/", locus.locus_svg_view, name="locus_svg"),
    path("locus/pdf/", locus.locus_pdf, name="locus_pdf"),
    path("gene/<str:gene_id>/", explore.gene, name="gene"),
    path("variant/<str:spec>/", locus.variant, name="variant"),
    path("variant/<str:spec>/predict/<slug:name>/", predict.variant, name="predict_variant"),
    # Help (G, 2026-11-28: the About pages folded in), its pages in the contents box's order (about.HELP_PAGES)
    path("help/", about.help_page, name="help"),
    path("help/files/", about.help_files, name="help_files"),
    path("help/scores/", about.methods, name="methods"),
    path("help/weights/", scoring.scoring, name="scoring"),
    path("help/data/", about.data, name="about_data"),
    path("help/run-locally/", about.run_locally, name="run_locally"),
    # their addresses before (links in reports, downloads and bookmarks)
    path("about/data/", RedirectView.as_view(pattern_name="snpportal:about_data", query_string=True, permanent=True)),
    path("about/methods/", RedirectView.as_view(pattern_name="snpportal:methods", query_string=True, permanent=True)),
    path("about/scoring/", RedirectView.as_view(pattern_name="snpportal:scoring", query_string=True, permanent=True)),
    path("run-locally/", RedirectView.as_view(pattern_name="snpportal:run_locally", query_string=True, permanent=True)),
    path("releases/", about.releases, name="releases"),
    path("species/", about.choose_species, name="species"),
    path("health/", health.health, name="health"),
    path("colours/", about.state_palette, name="state_palette"),
    path("results/<uuid:key>/", views.results, name="results"),
    path("results/<uuid:key>/status/", views.status, name="status"),
    path("results/<uuid:key>/snp/<int:row>/", locus.card, name="card"),
    path("results/<uuid:key>/snp/<int:row>/predict/<slug:name>/", predict.job, name="predict_job"),
    path("results/<uuid:key>/figure/<slug:name>.svg", views.figure, name="figure"),
    path("results/<uuid:key>/download/", views.download, name="download"),
    path("results/<uuid:key>/chip/", tools.chip, name="chip"),
    path("results/<uuid:key>/panel/", tools.design, name="panel_design"),
    path("results/<uuid:key>/delete/", views.delete, name="delete"),
    path("results/<uuid:key>/rename/", views.rename, name="rename"),
    path("results/<uuid:key>/rules/", rules.apply, name="rules_apply"),
    path("results/<uuid:key>/rules/preview/", rules.preview, name="rules_preview"),
    path("rules/weights.yaml", rules.standard_file, name="rules_standard"),
    path("rules/check/", rules.check, name="rules_check"),
    path("rules/download/", rules.download, name="rules_download"),
    # the known-loci catalogue page; POST genes or intervals -> a candidate job
    path("known-loci/", explore.known_loci, name="known_loci"),
    path("candidates/", explore.candidate_job, name="candidates"),
    # printable one-page report of a job
    path("results/<uuid:key>/report/", report.report, name="report"),
    path("results/<uuid:key>/tools/<slug:name>.svg", tools.figure, name="tool_figure"),  # the (unlinked) Panel tab's figures
    # GWAS summary statistics -> the results' Association and Locus tabs; figures, downloads, the regional plot's SVG
    path("gwas/", association.score, name="gwas_score"),
    path("results/<uuid:key>/association/", association.association, name="association"),
    path("results/<uuid:key>/association/<slug:name>.svg", association.figure, name="association_figure"),
    path("results/<uuid:key>/association/download/", association.download, name="association_download"),
    path("results/<uuid:key>/association/region/", association.region, name="association_region"),
]
