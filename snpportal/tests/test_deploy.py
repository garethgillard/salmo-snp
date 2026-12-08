"""The demo VM's deploy scripts on a mock of its folders. deploy/species.sh's cleanup rule (G, 2026-11-25): a release
the code no longer names is removed only when no job, Design panel or saved project kept there was made with it; and
a stale pool is replaced by the one published beside its release when that fits (G, 2026-12-08).
deploy/update.sh: the steps after the checkout are the new commit's own, and a commit the portal does not answer at
is taken back."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "deploy" / "species.sh"
UPDATE = SCRIPT.with_name("update.sh")


@pytest.mark.skipif(os.name == "nt", reason="a bash script of the Linux demo VM")
def test_cleanup_removes_only_unnamed_releases_nothing_was_made_with(tmp_path):
    root = tmp_path / "srv"
    (root / "venv" / "bin").mkdir(parents=True)
    (root / "venv" / "bin" / "python").symlink_to(sys.executable)
    serve = root / "salmo-snp" / "snpportal" / "snpportal" / "serve.py"
    serve.parent.mkdir(parents=True)
    names = 'RELEASE = "2026-11-24"  # the default\nRELEASES = {"atlantic_salmon": RELEASE, "rainbow_trout": "trout-2026-11-24"}\n'
    serve.write_text(names)
    for v in ("2026-11-05", "2026-11-20", "trout-2026-11-13", "trout-2026-11-24"):
        (root / "releases" / v).mkdir(parents=True)
        (root / "releases" / v / "manifest.json").write_text(json.dumps({"version": v}))
    (root / "release").mkdir()
    (root / "release" / "manifest.json").write_text(json.dumps({"version": "2026-11-24"}))
    job = root / "results" / "0000" / "job.json"  # a result made with the release before
    job.parent.mkdir(parents=True)
    job.write_text(json.dumps({"release": "2026-11-20"}))
    project = root / "projects" / "mine" / "v1" / "meta.json"  # a saved project version on an older trout release
    project.parent.mkdir(parents=True)
    project.write_text(json.dumps({"release": "trout-2026-11-13"}))

    def cleanup():
        out = subprocess.run(["bash", str(SCRIPT), "cleanup"], env={**os.environ, "SNPPORTAL_ROOT": str(root)},
                             capture_output=True, text=True)
        return out.stdout, sorted(p.name for p in (root / "releases").iterdir())

    said, left = cleanup()
    assert left == ["2026-11-20", "trout-2026-11-13", "trout-2026-11-24"]  # only the one nothing was made with went
    assert "release 2026-11-05 removed" in said and "release 2026-11-20 kept" in said
    job.unlink()  # the result expired, but a file that can't be read stops the look: nothing goes on a guess
    project.write_text("{not json")
    assert cleanup()[1] == ["2026-11-20", "trout-2026-11-13", "trout-2026-11-24"]
    serve.write_text("")  # nor when the names can't be read
    project.unlink()
    assert cleanup()[1] == ["2026-11-20", "trout-2026-11-13", "trout-2026-11-24"]
    serve.write_text(names)
    assert cleanup()[1] == ["trout-2026-11-24"]  # the named release stays, with the default one beside releases/
    assert (root / "release" / "manifest.json").exists()


@pytest.mark.skipif(os.name == "nt", reason="a bash script of the Linux demo VM")
def test_a_stale_pool_is_replaced_by_a_published_one_that_fits(tmp_path):
    """After a change to weights.yaml or snpscore, species.sh takes the pool published beside a named release (the
    Orion chat publishes them) only when it was made for the code installed here and has all its sites; any other
    pool stays stale, for the deploy workflow to build on GitHub's runner (G, 2026-12-08)."""
    import duckdb
    from snpscore.pool import stale, stamp
    root, data = tmp_path / "srv", tmp_path / "data"
    (root / "venv" / "bin").mkdir(parents=True)
    (root / "venv" / "bin" / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')  # with snpscore (a venv's too)
    (root / "venv" / "bin" / "python").chmod(0o755)
    serve = root / "salmo-snp" / "snpportal" / "snpportal" / "serve.py"
    serve.parent.mkdir(parents=True)
    serve.write_text('RELEASE = "salmon-1"\nRELEASES = {"atlantic_salmon": RELEASE, "rainbow_trout": "trout-1"}\n')

    def pool(folder, version, sites, **made):  # a pool of `sites` rows whose background.json says `made`
        folder.mkdir(parents=True, exist_ok=True)
        duckdb.connect().execute(f"COPY (SELECT range AS pos FROM range({sites})) TO '{folder / 'pool.parquet'}' (FORMAT parquet)")
        (folder / "background.json").write_text(json.dumps({"release": version, "n_sites": sites, **stamp(), **made}))

    for folder, v in ((root / "release", "salmon-1"), (root / "releases" / "trout-1", "trout-1")):
        (folder / "manifest.json").parent.mkdir(parents=True)
        (folder / "manifest.json").write_text(json.dumps({"version": v}))
        pool(folder / "pool", v, 3, weights_sha256="the rules before")
    published = data / "releases" / "salmon-1" / "pool"
    pool(published, "salmon-1", 4, n_sites=5)  # made for this code, but cut short on the way
    pool(data / "releases" / "trout-1" / "pool", "trout-1", 4, weights_sha256="other rules")

    def deploy():
        env = {**os.environ, "SNPPORTAL_ROOT": str(root), "SALMO_SNP_DATA_URL": data.as_uri()}
        return subprocess.run(["bash", str(SCRIPT)], env=env, capture_output=True, text=True)

    out = deploy()
    assert stale(root / "release") and stale(root / "releases" / "trout-1"), out.stderr  # neither is taken
    assert out.stderr.count("none published fits this code") == 2
    pool(published, "salmon-1", 4)
    out = deploy()
    assert not stale(root / "release") and "public pool of salmon-1 taken" in out.stdout, out.stderr
    assert duckdb.connect().execute(f"SELECT count(*) FROM '{root / 'release' / 'pool' / 'pool.parquet'}'").fetchall() == [(4,)]
    assert stale(root / "releases" / "trout-1")  # left to the workflow
    assert not list(root.rglob(".pool-*")) and not list(root.rglob("pool.previous"))


@pytest.mark.skipif(os.name == "nt", reason="a bash script of the Linux demo VM")
def test_update_runs_the_steps_of_the_commit_it_deploys(tmp_path):
    """A change to update.sh's own steps (a package more in its pip line) takes effect in the deploy that brings it:
    the script checks the commit out and runs that commit's steps. Until 2026-11-25 it took a second deploy."""
    root, origin, stubs = tmp_path / "srv", tmp_path / "origin", tmp_path / "bin"
    git = ["git", "-c", "user.name=test", "-c", "user.email=test@example.org", "-c", "init.defaultBranch=main"]
    script = UPDATE.read_text()
    assert '-e "snpportal[chrombpnet]"\n' in script

    def commit(files):  # {path in the repository: text}; returns the commit
        for name, text in files.items():
            (origin / name).parent.mkdir(parents=True, exist_ok=True)
            (origin / name).write_text(text)
        subprocess.run([*git, "-C", str(origin), "add", "-A"], check=True)
        subprocess.run([*git, "-C", str(origin), "commit", "-q", "-m", "a change"], check=True)
        return subprocess.run([*git, "-C", str(origin), "rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()

    origin.mkdir()
    subprocess.run([*git, "init", "-q", str(origin)], check=True)
    commit({"snpportal/deploy/update.sh": script, "snpportal/deploy/species.sh": "exit 0\n", "snpportal/manage.py": ""})
    subprocess.run([*git, "clone", "-q", str(origin), str(root / "salmo-snp")], check=True)  # the VM's checkout
    (root / "venv" / "bin").mkdir(parents=True)
    (root / "venv" / "bin" / "python").symlink_to(sys.executable)
    (root / "env").write_text("DJANGO_ALLOWED_HOSTS=demo.example,127.0.0.1\n")
    stubs.mkdir()
    for path, body in ((stubs / "sudo", "exit 0"), (stubs / "sleep", "exit 0"),  # the restart, and the wait after it
                       (stubs / "curl", f'[ -e "{root}/salmo-snp/broken" ] && echo 500 || echo 200'),  # the portal's answer
                       (root / "venv" / "bin" / "pip", f'echo "$@" >> "{root}/pip.log"')):
        path.write_text(f"#!/bin/sh\n{body}\n")
        path.chmod(0o755)

    def deploy(sha):
        env = {**os.environ, "SNPPORTAL_ROOT": str(root), "PATH": f"{stubs}{os.pathsep}{os.environ['PATH']}", "HOME": str(tmp_path)}
        env.pop("SSH_ORIGINAL_COMMAND", None)
        out = subprocess.run(["bash", str(root / "salmo-snp" / "snpportal" / "deploy" / "update.sh"), sha], env=env,
                             capture_output=True, text=True)
        head = subprocess.run([*git, "-C", str(root / "salmo-snp"), "rev-parse", "HEAD"], capture_output=True, text=True)
        return out, head.stdout.strip()

    more = commit({"snpportal/deploy/update.sh": script.replace('-e "snpportal[chrombpnet]"\n', '-e "snpportal[chrombpnet]" one-more-package\n')})
    out, head = deploy(more)
    assert out.returncode == 0 and head == more and "deployed" in out.stdout, out.stderr
    assert "one-more-package" in (root / "pip.log").read_text().splitlines()[-1]  # the new commit's pip line, at once
    out, head = deploy(commit({"broken": ""}))  # a commit the portal does not answer at
    assert out.returncode == 1 and head == more and "back to" in out.stderr  # taken back, and the deploy fails


@pytest.mark.skipif(os.name == "nt", reason="a bash script of the Linux demo VM")
def test_update_runs_the_published_image(tmp_path):
    """update.sh image (G, 2026-11-26): the image named by salmobase's docker/latest.json is loaded, the checkout moves
    to its tag (whose species.sh fetches the releases), the container takes the port from the checkout's gunicorn with
    the VM's settings but never builds a pool; one that does not answer gives the port back; a commit's deploy goes back
    to the checkout's gunicorn."""
    root, origin, stubs = tmp_path / "srv", tmp_path / "origin", tmp_path / "bin"
    git = ["git", "-c", "user.name=test", "-c", "user.email=test@example.org", "-c", "init.defaultBranch=main"]
    origin.mkdir()
    subprocess.run([*git, "init", "-q", str(origin)], check=True)
    files = {"snpportal/deploy/update.sh": UPDATE.read_text(), "snpportal/deploy/species.sh": "exit 0\n",
             "snpportal/deploy/image.sh": f'echo "load $2" >> "{root}/image.log"\n', "snpportal/manage.py": "",
             "snpportal/snpportal/serve.py": 'DATA_URL = "https://data.example/salmo-snp"\n'}
    for name, text in files.items():
        (origin / name).parent.mkdir(parents=True, exist_ok=True)
        (origin / name).write_text(text)
    subprocess.run([*git, "-C", str(origin), "add", "-A"], check=True)
    subprocess.run([*git, "-C", str(origin), "commit", "-q", "-m", "v9.9.9"], check=True)
    subprocess.run([*git, "-C", str(origin), "tag", "v9.9.9"], check=True)
    subprocess.run([*git, "clone", "-q", str(origin), str(root / "salmo-snp")], check=True)
    (root / "venv" / "bin").mkdir(parents=True)
    (root / "venv" / "bin" / "python").symlink_to(sys.executable)
    (root / "venv" / "bin" / "pip").write_text("#!/bin/sh\nexit 0\n")
    (root / "venv" / "bin" / "pip").chmod(0o755)
    (root / "env").write_text("DJANGO_SETTINGS_MODULE=snpsite.settings\nDJANGO_ALLOWED_HOSTS=demo.example\n"
                              "DJANGO_STATIC_ROOT=/srv/snpportal/static\nSNPSCORE_RELEASE=/srv/snpportal/release\n")
    stubs.mkdir()
    docker = f"""echo "$@" >> "{root}/docker.log"
case "$1" in
  info) exit 0 ;;
  ps) [ -e "{root}/running" ] && echo abc123; exit 0 ;;
  image) exit 1 ;;
  run) touch "{root}/running" ;;
  rm) rm -f "{root}/running" ;;
esac"""
    for path, body in ((stubs / "sudo", f'echo "$@" >> "{root}/sudo.log"'), (stubs / "sleep", "exit 0"), (stubs / "docker", docker),
                       (stubs / "curl", f'case "$*" in *latest.json*) echo \'{{"version": "9.9.9"}}\' ;; '
                                        f'*) [ -e "{root}/broken" ] && echo 500 || echo 200 ;; esac')):
        path.write_text(f"#!/bin/sh\n{body}\n")
        path.chmod(0o755)

    def update(what):
        env = {**os.environ, "SNPPORTAL_ROOT": str(root), "PATH": f"{stubs}{os.pathsep}{os.environ['PATH']}", "HOME": str(tmp_path)}
        env.pop("SSH_ORIGINAL_COMMAND", None)
        return subprocess.run(["bash", str(root / "salmo-snp" / "snpportal" / "deploy" / "update.sh"), what], env=env,
                              capture_output=True, text=True)

    out = update("image")
    assert out.returncode == 0 and "deployed the image salmo-snp:9.9.9" in out.stdout, out.stderr
    assert "load https://data.example/salmo-snp/docker/salmo-snp-9.9.9.docker.tar.gz" in (root / "image.log").read_text()
    run = next(line for line in (root / "docker.log").read_text().splitlines() if line.startswith("run "))
    assert f"--env-file {root}/image.env" in run and f"-v {root}:{root}" in run and "-p 127.0.0.1:8000:8000 salmo-snp:9.9.9" in run
    settings = (root / "image.env").read_text()
    assert "DJANGO_STATIC_ROOT" not in settings and "DJANGO_ALLOWED_HOSTS=demo.example" in settings
    assert "SNPPORTAL_POOL_BUILD=0" in settings  # the VM's 2 GB never build a pool
    assert "systemctl stop snpportal" in (root / "sudo.log").read_text()
    tag = subprocess.run([*git, "-C", str(root / "salmo-snp"), "describe", "--tags"], capture_output=True, text=True).stdout.strip()
    assert tag == "v9.9.9"
    (root / "broken").touch()  # an image that does not answer: the checkout's portal takes the port back
    out = update("image 9.9.9")
    assert out.returncode == 1 and "back to the checkout's portal" in out.stderr and not (root / "running").exists()
    assert (root / "sudo.log").read_text().splitlines()[-1] == "systemctl start snpportal"
    (root / "broken").unlink()
    assert update("image").returncode == 0 and (root / "running").exists()
    out = update(subprocess.run([*git, "-C", str(origin), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip())
    assert out.returncode == 0 and "deployed" in out.stdout and not (root / "running").exists(), out.stderr  # a commit: gunicorn again
    assert "systemctl enable -q snpportal" in (root / "sudo.log").read_text()
