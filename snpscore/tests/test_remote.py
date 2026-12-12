"""Remote reader (bbi, fasta) against a local range server with SYNTHETIC bigWigs written at test time. Offline,
except the timings test (SNPSCORE_LIVE=1)."""
import gc
import os
import shutil
import threading
import time
from pathlib import Path

import pytest
import yaml

from bbi_writer import synthetic_atac
from range_server import RangeServer
from snpscore import bbi
from snpscore.fasta import Fasta

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT.parent / "snpdata"  # the release build: layers.yaml, fixture, prep/, catalogue, data/, release/
GENOME = "Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz"
CONDITIONS = ["Brain_Immature_Female", "Brain_Mature_Male", "Gonad_Mature_Male"]
NAME = "ATAC_Brain_Immature_Female_R1_SYNTHETIC.bw"
REGISTRY = DATA / "tracks.yaml"  # the repo copy that `snpdata build` copies into releases


def live(test):
    """Marked 'live' (pytest -m live) and skipped unless SNPSCORE_LIVE=1."""
    skip = pytest.mark.skipif(os.environ.get("SNPSCORE_LIVE") != "1", reason="needs salmobase (SNPSCORE_LIVE=1)")
    return pytest.mark.live(skip(test))


def dev(test):
    """Marked 'dev' (pytest -m dev) and skipped unless SNPSCORE_DEV=1."""
    skip = pytest.mark.skipif(os.environ.get("SNPSCORE_DEV") != "1", reason="needs release/dev (SNPSCORE_DEV=1)")
    return pytest.mark.dev(skip(test))


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    d = tmp_path_factory.mktemp("tracks")
    items = {c: synthetic_atac(d / f"ATAC_{c}_R1_SYNTHETIC.bw", seed=i) for i, c in enumerate(CONDITIONS)}
    for ext in ("", ".fai", ".gzi"):
        shutil.copy(DATA / "tests" / "fixture" / (GENOME + ext), d)
    return d, items


@pytest.fixture(scope="module")
def server(folder):
    with RangeServer(folder[0], delay=3) as s:
        yield s


@pytest.fixture
def remote(server, monkeypatch):
    """The range server, allowed by the URL policy, with cold caches and an empty request log."""
    monkeypatch.setattr(bbi, "ALLOWED_HOSTS", {"127.0.0.1"})
    monkeypatch.setattr(bbi, "ALLOWED_SCHEMES", ("http",))
    bbi.clear_caches()
    server.requests.clear()
    server.connections = 0
    return server


def test_read_back(folder, remote):
    items = folder[1]["Brain_Immature_Female"]
    for f in (bbi.BBIFile(folder[0] / NAME), bbi.open_bbi(remote.url + NAME)):
        assert f.values("25", 0, 10 ** 9) == [(s, e, v) for _, s, e, v in items]  # raw level, exactly
        assert f.values("25", 28_960_003, 28_960_011) == [(s, e, v) for _, s, e, v in items if s < 28_960_011 and e > 28_960_003]
        # 100 bins of 1000 bp come from the 1000 bp zoom level, one record per bin (items are 2 bp)
        means = [sum(v for _, s, _, v in items[i * 500:(i + 1) * 500]) / 500 for i in range(100)]
        assert f.bins("25", 28_950_000, 29_050_000, 100) == pytest.approx(means, rel=1e-6)
        assert f.bins("21", 0, 1000, 4) == [None] * 4 and f.bins("ssa25", 0, 1000, 4) == [None] * 4
        for start, end, n in ((0, 1000, 0), (1000, 1000, 4)):
            with pytest.raises(ValueError):
                f.bins("25", start, end, n)


def test_salmobase_files_from_its_own_disk(folder, tmp_path, monkeypatch):
    """Where the portal runs on the salmobase server (SNPSCORE_SALMOBASE names its datafiles folder), an address under
    salmobase's datafiles is the file in that folder: tracks and the genome are read from the disk, with no request.
    A file that is not there, and an address that would leave the folder, are read from their address as before."""
    from snpscore.annotate import genome_location
    served = tmp_path / "datafiles"
    (served / "datasets" / "x").mkdir(parents=True)
    (served / "genomes").mkdir()
    shutil.copy(folder[0] / NAME, served / "datasets" / "x" / NAME)
    for ext in ("", ".fai", ".gzi"):
        shutil.copy(folder[0] / (GENOME + ext), served / "genomes")
    (tmp_path / "outside.bw").write_bytes(b"not served")
    track, genome = bbi.SALMOBASE + "datasets/x/" + NAME, bbi.SALMOBASE + "genomes/" + GENOME
    assert bbi.local(track) == track  # not on the server: nothing changes
    monkeypatch.setenv("SNPSCORE_SALMOBASE", str(served))
    assert bbi.local(track) == os.path.realpath(served / "datasets" / "x" / NAME)
    for elsewhere in (bbi.SALMOBASE + "datasets/x/missing.bw", bbi.SALMOBASE + "datasets/../../outside.bw",
                      "https://ftp.ensembl.org/datasets/x/" + NAME, str(folder[0] / NAME)):
        assert bbi.local(elsewhere) == elsewhere
    bbi.clear_caches()
    items = folder[1]["Brain_Immature_Female"]
    assert bbi.open_bbi(track).values("25", 0, 10 ** 9) == [(s, e, v) for _, s, e, v in items]
    there = genome_location({"genome": {"url": genome, "file": GENOME}})
    assert there == os.path.realpath(served / "genomes" / GENOME)
    assert Fasta(genome).fetch("25", 28_960_000, 28_960_010) == Fasta(folder[0] / GENOME).fetch("25", 28_960_000, 28_960_010)
    assert bbi.STATS["requests"] == 0  # the track, the genome and its two indexes: all from the disk
    (served / "genomes" / (GENOME + ".gzi")).unlink()  # without an index the genome is read from its address
    assert genome_location({"genome": {"url": genome, "file": GENOME}}) == genome


def test_request_counts(folder, remote):
    local = bbi.BBIFile(folder[0] / NAME)
    f = bbi.open_bbi(remote.url + NAME)
    block = 28_950_000 + 185 * 512  # data blocks hold 256 items of 2 bp; this one is past bbi.HEAD
    f.bins("25", block + 50, block + 450, 40)
    assert len(remote.requests) <= 3 and remote.connections == 1  # header, R-tree root, one data block; kept alive
    n = len(remote.requests)
    f.bins("25", block + 100, block + 300, 20)  # same data block
    assert bbi.open_bbi(remote.url + NAME) is f and len(remote.requests) == n
    f.bins("25", 28_950_000, 29_050_000, 50)  # 2 kb per bin: zoom level only, no raw data block
    wide = remote.requests[n:]
    assert wide and not any(local.data_offset <= start < local.index_offset for _, start, _ in wide)


def test_connections_closed_with_thread(remote):
    """A connection made by a thread that has ended (a Django request, an inline job) is closed, not leaked."""
    for _ in range(5):
        t = threading.Thread(target=bbi.read_all, args=(remote.url + GENOME + ".fai",))
        t.start()
        t.join()
    gc.collect()
    until = time.monotonic() + remote.delay + 2  # the server sees a close a moment later (after a slow-mode sleep)
    while remote.open and time.monotonic() < until:
        time.sleep(0.01)
    assert remote.connections == 5 and remote.open == 0


def test_slot_wait_respects_deadline(remote):
    """With every connection slot to the host busy, a task gives up at its deadline instead of blocking its worker."""
    slots = bbi._SLOTS["127.0.0.1"]
    for _ in range(bbi.MAX_PER_HOST):
        slots.acquire()
    try:
        t = time.monotonic()
        with pytest.raises(TimeoutError):
            bbi._bins_task(remote.url + NAME, "25", 0, 1000, 4, time.monotonic() + 0.3)
        assert time.monotonic() - t < 1
    finally:
        for _ in range(bbi.MAX_PER_HOST):
            slots.release()
    assert remote.requests == []


def test_fault_modes(remote):
    with pytest.raises(bbi.RemoteError, match="206"):
        bbi.BBIFile(remote.url + "no-range/" + NAME)
    urls = [remote.url + f"ATAC_{c}_R1_SYNTHETIC.bw" for c in CONDITIONS[:2]]
    urls.append(remote.url + f"slow/ATAC_{CONDITIONS[2]}_R1_SYNTHETIC.bw")
    t = time.monotonic()
    out = bbi.bins_many(urls, "25", 28_990_000, 29_000_000, 20, deadline=1.0)
    assert time.monotonic() - t < 2.0
    assert out[0] and out[1] and out[0] != out[1] and out[2] is None


@pytest.mark.parametrize("url", ["http://salmobase.org/x.bw", "https://example.org/x.bw", "ftp://ftp.ensembl.org/x.bw",
                                 "https://user@salmobase.org/x.bw", "https://:x@salmobase.org/x.bw",
                                 "https://salmobase.org.example.org/x.bw", "https://salmobase.org:22/x.bw",
                                 "https://salmobase.org:x/x.bw"])
def test_url_policy(url):
    for read in (bbi.BBIFile, bbi.read_all, Fasta):
        with pytest.raises(ValueError, match="only https"):
            read(url)
    assert bbi.bins_many([url], "25", 0, 10, 1) == [None]
    bbi.check_url("https://salmobase.org:443/x.bw")


def test_remote_fasta(folder, remote):
    local, far = Fasta(folder[0] / GENOME), Fasta(remote.url + GENOME)
    assert far.fetch("25", 28_996_300, 28_996_420) == local.fetch("25", 28_996_300, 28_996_420)
    assert len(local.fetch("25", 28_996_300, 28_996_420)) == 120


@live
def test_live_timings(capsys):
    """Cold and warm timings and request counts for 1 and 8 salmobase ATAC bigWigs (reported, not a gate)."""
    cfg = yaml.safe_load(REGISTRY.read_text())
    urls = [t["url"] for t in cfg["tracks"] if t["assay"] == "ATAC" and t["replicate"] == "R1" and t["tissue"] in ("Brain", "Gonad")][:8]
    lines = []

    def run(label, us, start, end):
        n, t = bbi.STATS["requests"], time.monotonic()
        out = bbi.bins_many(us, "25", start, end, 600, deadline=30)
        lines.append(f"{len(us)} track(s) {label:28} {time.monotonic() - t:6.2f} s {bbi.STATS['requests'] - n:4} requests")
        assert all(b and any(v is not None for v in b) for b in out)

    for us in (urls[:1], urls):
        bbi.clear_caches()
        run("cold open + 20 kb", us, 28_980_000, 29_000_000)
        run("warm 20 kb", us, 28_980_000, 29_000_000)
        run("open, cold 2 Mb", us, 28_000_000, 30_000_000)
        run("warm 2 Mb", us, 28_000_000, 30_000_000)
        bbi.clear_caches()
        run("cold open + 2 Mb", us, 28_000_000, 30_000_000)
    with capsys.disabled():
        print("\n" + "\n".join(lines))


def test_https_context_without_certificates_of_its_own(monkeypatch, tmp_path):
    """A Python without CA certificates of its own (python.org's on macOS, until its 'Install Certificates' step)
    trusts the system's bundle, so `salmo-snp download` and the locus browser reach salmobase (G's Mac, 2026-12-12)."""
    import ssl
    system = tmp_path / "cert.pem"
    system.write_text("the system's bundle")
    monkeypatch.setattr(bbi, "SYSTEM_CERTS", str(system))
    monkeypatch.setattr(ssl, "create_default_context", lambda cafile=None: cafile)  # the bundle it would load
    for name in ("SNPSCORE_CA_FILE", "SSL_CERT_FILE"):
        monkeypatch.delenv(name, raising=False)
    paths = lambda own: lambda: ssl.DefaultVerifyPaths(own, None, "SSL_CERT_FILE", "", "SSL_CERT_DIR", "")  # noqa: E731
    monkeypatch.setattr(ssl, "get_default_verify_paths", paths(None))
    assert bbi.https_context() == str(system)  # none of its own: the system's
    monkeypatch.setattr(ssl, "get_default_verify_paths", paths("/its/own/cert.pem"))
    assert bbi.https_context() is None  # its own, as before
    monkeypatch.setenv("SNPSCORE_CA_FILE", "/given.pem")
    assert bbi.https_context() == "/given.pem"
