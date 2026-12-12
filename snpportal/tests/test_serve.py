"""The local install's data path: snpdata publish lays out the fixture release and its raw files as they go online,
salmo-snp download fetches the release and the genome from that folder (a web server, or a disk) and checks every file,
and serve finds them. A damaged release is refused with a reason."""
import functools
import http.server
import json
import threading

import pytest

from snpdata import build, publish
from snpportal import serve
from snpscore.release import check

from conftest import DATA


@pytest.fixture(scope="module")
def site(tmp_path_factory):
    """The published data folder: releases/<version>/, releases/latest.json and raw/ (with the genome)."""
    tmp = tmp_path_factory.mktemp("pub")
    release = build(DATA / "layers.yaml", DATA / "tests" / "fixture", tmp / "2026-01-01")
    publish(release, tmp / "site", DATA / "layers.yaml", DATA / "tests" / "fixture")
    return tmp / "site"


@pytest.fixture(autouse=True)
def genome_dir(monkeypatch):
    """download sets SNPSCORE_GENOME_DIR for a pool built here, as serve does: recorded, so it is undone after each test."""
    monkeypatch.setenv("SNPSCORE_GENOME_DIR", "")


@pytest.fixture(scope="module")
def url(site):
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(site))
    handler.log_message = lambda *a: None
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{server.server_port}"
    server.shutdown()


def test_publish_layout(site):
    assert json.loads((site / "releases" / "latest.json").read_text()) == {"version": "2026-01-01"}
    assert (site / "releases" / "2026-01-01" / "SHA256SUMS").exists() and (site / "raw" / "SHA256SUMS").exists()
    assert (site / "raw" / "Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz.gzi").exists()


@pytest.mark.parametrize("where", ["url", "folder"])
def test_download(site, url, where, tmp_path, monkeypatch):
    monkeypatch.setattr(serve, "HOME", tmp_path)
    got = serve.download("latest", url if where == "url" else site)
    assert got == tmp_path / "releases" / "2026-01-01" and serve.pick_release() == got and not check(got)
    names = [line.split("  ", 1)[1] for line in (site / "releases" / "2026-01-01" / "SHA256SUMS").read_text().splitlines()]
    assert all((got / n).read_bytes() == (site / "releases" / "2026-01-01" / n).read_bytes() for n in names)
    assert serve.local_genome(got) == tmp_path / "genome" / "Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz"


def test_an_update_fetches_only_what_changed(site, tmp_path, monkeypatch, capsys):
    """Most layers are the same file in the next release, byte for byte: download copies those from the release
    installed here and fetches the rest. A file here that no longer has its checksum is fetched like a new one."""
    import shutil

    from snpdata.build import write_sums
    monkeypatch.setattr(serve, "HOME", tmp_path / "home")
    first = serve.download("2026-01-01", site, genome=False)
    new = shutil.copytree(site / "releases" / "2026-01-01", tmp_path / "site" / "releases" / "2026-01-02")
    (new / "manifest.json").write_text((new / "manifest.json").read_text().replace('"version": "2026-01-01"', '"version": "2026-01-02"'))
    write_sums(new)
    (first / "gerp.parquet").write_bytes(b"damaged since it was installed")
    fetched, copy = [], serve.copy
    monkeypatch.setattr(serve, "copy", lambda source, name, target: (fetched.append((str(source), name)), copy(source, name, target))[1])
    capsys.readouterr()
    got = serve.download("2026-01-02", tmp_path / "site", genome=False)
    assert sorted(name for source, name in fetched if source.startswith(str(tmp_path / "site"))) == ["gerp.parquet", "manifest.json"]
    assert not check(got) and "files are unchanged since a release installed here" in capsys.readouterr().out


def test_the_published_pool_when_it_fits(site, tmp_path, monkeypatch):
    """The pool published beside a release (releases/<version>/pool/, built with the genome where the release was
    built, so with coding consequences) is fetched when it was made with the rules and the snpscore in use and all of
    it arrived; else it is built here, with the genome the download put in the data folder."""
    import shutil

    from snpdata.build import write_sums
    from snpscore.pool import build_pool, stale
    pub = shutil.copytree(site, tmp_path / "site")
    release = pub / "releases" / "2026-01-01"
    m = json.loads((release / "manifest.json").read_text())
    m["genome"]["path"] = None  # as a published release: the build machine's copy of the genome is not here
    (release / "manifest.json").write_text(json.dumps(m, indent=2))
    write_sums(release)
    monkeypatch.setenv("SNPSCORE_GENOME_DIR", str(pub / "raw"))  # where it is built, the genome is on the disk
    made = json.loads((build_pool(release) / "background.json").read_text())
    assert made["assay_checked"]
    monkeypatch.setenv("SNPSCORE_GENOME_DIR", "")
    fetched, copy = [], serve.copy
    monkeypatch.setattr(serve, "copy", lambda source, name, target: (fetched.append(name), copy(source, name, target))[1])

    def install(home, **kw):
        fetched.clear()
        monkeypatch.setattr(serve, "HOME", tmp_path / home)
        got = serve.download("2026-01-01", pub, **kw)
        assert not stale(got)
        return json.loads((got / "pool" / "background.json").read_text())

    assert install("fits", genome=False) == made and "pool.parquet" in fetched  # no genome needed for it
    (release / "pool" / "background.json").write_text(json.dumps({**made, "weights_sha256": "other rules"}))
    built = install("other rules")  # made with other rules: built here, with the genome just downloaded
    assert "pool.parquet" not in fetched and built["assay_checked"] and built["weights_sha256"] == made["weights_sha256"]
    (release / "pool" / "background.json").write_text(json.dumps(made))
    data = (release / "pool" / "pool.parquet").read_bytes()
    (release / "pool" / "pool.parquet").write_bytes(data[:len(data) // 2])
    built = install("cut short", genome=False)  # cut short on the way: built here, and without the genome no sequence step
    assert "pool.parquet" in fetched and not built["assay_checked"]
    assert not (tmp_path / "cut short" / "releases" / "2026-01-01" / "pool" / "pool.parquet.part").exists()


def test_damaged_files_are_refused(site, tmp_path, monkeypatch):
    monkeypatch.setattr(serve, "HOME", tmp_path)
    folder = serve.download("2026-01-01", site, genome=False)
    published = site / "releases" / "2026-01-01" / "manifest.json"
    original = published.read_text()
    try:
        published.write_text("{}")  # the published copy changes: the download refuses it
        (folder / "manifest.json").unlink()
        with pytest.raises(SystemExit, match="does not match its sha256"):
            serve.download("2026-01-01", site, genome=False)
    finally:
        published.write_text(original)


def test_check_names_the_problem(site, tmp_path):
    import shutil
    release = shutil.copytree(site / "releases" / "2026-01-01", tmp_path / "r")
    m = json.loads((release / "manifest.json").read_text())
    del m["layers"][0]["columns"]  # as a hand-edited manifest once lacked it
    (release / "manifest.json").write_text(json.dumps(m))
    assert check(release) == [f"layer {m['layers'][0]['name']}: manifest.json lacks columns"]


def test_own_rules_outlive_an_update(tmp_path, monkeypatch, capsys):
    """S7: `salmo-snp rules --copy` puts the tier rules in the data folder, which an update of the package leaves
    alone; every salmo-snp command then uses them (SNPSCORE_WEIGHTS), and a mistake in them is named by its key."""
    from snpscore import score
    monkeypatch.setattr(serve, "HOME", tmp_path)
    monkeypatch.setenv("SNPSCORE_WEIGHTS", "")  # recorded, so the value main() sets is undone after the test
    serve.main(["rules"])
    assert "shipped with snpscore" in capsys.readouterr().out
    serve.main(["rules", "--copy"])
    own = tmp_path / "weights.yaml"
    assert own.read_text() == score.WEIGHTS.read_text()
    monkeypatch.setenv("SNPSCORE_WEIGHTS", "")  # as a new start of salmo-snp
    serve.main(["info"])
    assert f"tier rules    {own} (your own;" in capsys.readouterr().out
    assert score.rules_file() == own
    own.write_text(own.read_text().replace("  utr: 1", "  utr: -1"))
    with pytest.raises(SystemExit, match="'utr' is -1"):
        serve.main(["rules"])
    with pytest.raises(SystemExit, match="is there already"):
        serve.main(["rules", "--copy"])


def test_serve_downloads_what_it_lacks(site, tmp_path, monkeypatch, capsys):
    """`salmo-snp serve` downloads this version's release the first time, as the Docker image's first start does (G,
    2026-12-12: "make it foolproof and less commands"); without a network it uses a release here, or says how to get
    one. Other species only when a release of theirs is here."""
    monkeypatch.setattr(serve, "HOME", tmp_path)
    monkeypatch.setattr(serve, "DATA_URL", str(site))
    monkeypatch.setattr(serve, "RELEASES", {"atlantic_salmon": "2026-01-01", "rainbow_trout": "trout-2099-01-01"})
    serve.fetch()
    assert serve.installed("2026-01-01") and "downloading release 2026-01-01" in capsys.readouterr().out
    serve.fetch()  # here, checked: nothing to fetch, and no trout release is asked for
    assert "downloading" not in capsys.readouterr().out
    monkeypatch.setattr(serve, "RELEASES", {"atlantic_salmon": "2099-01-01"})  # a newer version's, not published
    serve.fetch()
    assert "could not download 2099-01-01" in capsys.readouterr().out and serve.pick_release().name == "2026-01-01"
    monkeypatch.setattr(serve, "HOME", tmp_path / "empty")
    with pytest.raises(SystemExit, match="--from <folder>"):
        serve.fetch()


def test_the_newest_salmon_release_without_this_versions(tmp_path, monkeypatch):
    """Without the release this version names, `serve` takes the newest Atlantic salmon release by its build date:
    names alone sort the species together (rainbow_trout-... after atlantic_salmon-..., trout-... after 2026-...)."""
    for name, created, species in (("2026-11-25", "2026-11-25", None), ("trout-2026-11-25", "2026-11-25", "rainbow_trout"),
                                   ("atlantic_salmon-Ssal_v3.1-2026-11-26", "2026-11-26", None),
                                   ("rainbow_trout-USDA_OmykA_1.1-2026-11-27", "2026-11-27", "rainbow_trout")):
        (tmp_path / "releases" / name).mkdir(parents=True)
        (tmp_path / "releases" / name / "manifest.json").write_text(json.dumps(
            {"version": name, "created": created, **({"species": {"key": species}} if species else {})}))
    monkeypatch.setattr(serve, "HOME", tmp_path)
    monkeypatch.setattr(serve, "RELEASE", "atlantic_salmon-Ssal_v3.1-2099-01-01")
    assert serve.pick_release().name == "atlantic_salmon-Ssal_v3.1-2026-11-26"


def test_one_install_from_the_root():
    """`pip install git+https://github.com/garethgillard/salmo-snp` (G, 2026-11-29: "just be the repo, not sub
    directories") builds the root's pyproject.toml: one distribution, salmo-snp, with snpscore's and the portal's
    packages. It must say what the folders' own pyproject.toml files say (versions, dependencies, extras, commands,
    package files), which stay for installing one alone."""
    import tomllib
    repo = DATA.parent
    root, portal, score = (tomllib.loads((d / "pyproject.toml").read_text())
                           for d in (repo, repo / "snpportal", repo / "snpscore"))
    r, p, s = root["project"], portal["project"], score["project"]
    assert r["name"] == p["name"] == "salmo-snp" and r["version"] == p["version"] == s["version"]
    assert r["requires-python"] == p["requires-python"] == s["requires-python"]
    assert sorted(r["dependencies"]) == sorted({*p["dependencies"], *s["dependencies"]} - {"snpscore"})
    assert r["optional-dependencies"] == p["optional-dependencies"]
    assert r["scripts"] == {**p["scripts"], **s["scripts"]}
    data = root["tool"]["setuptools"]["package-data"]
    assert data == {**portal["tool"]["setuptools"]["package-data"], **score["tool"]["setuptools"]["package-data"]}
    assert root["tool"]["setuptools"]["packages"]["find"]["where"] == ["snpscore/src", "snpportal"]


def test_snpscore_version_however_installed(monkeypatch):
    """Pools, jobs and releases record snpscore's version: from the root's single distribution it is salmo-snp's."""
    import importlib.metadata
    import snpscore
    from snpscore.pool import stamp
    real = importlib.metadata.version

    def only_the_app(name):  # as after `pip install git+https://github.com/garethgillard/salmo-snp`
        if name == "snpscore":
            raise importlib.metadata.PackageNotFoundError(name)
        return real(name) if name != "salmo-snp" else "0.1.0"
    monkeypatch.setattr(importlib.metadata, "version", only_the_app)
    assert snpscore.package_version() == "0.1.0" and stamp()["snpscore_version"] == "0.1.0"
