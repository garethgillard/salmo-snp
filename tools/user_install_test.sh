#!/usr/bin/env bash
# The new user's path, as the README gives it, on the test fixture. Step 1: a venv made with the given Python, and
# pip's install of the app (one package, salmo-snp: snpscore and the portal, with the predictions extra) from the wheel
# built from the repository's root, with the newest dependencies it allows. Publish the fixture release, under the
# name this version expects, as the data folder (snpdata, installed beside it only for that). Step 2: salmo-snp
# download (the release and the genome, from that folder) and salmo-snp serve; then the pages, a job, snpscore
# annotate and salmo-snp info. That serve downloads what it lacks by itself is snpportal/tests/test_serve.py's.
#   bash tools/user_install_test.sh [python]      (default python3, in place of the README's 3.12; CI: Linux on every
#                                                  pull request with the oldest and newest Python, macOS and Windows in
#                                                  .github/workflows/platforms.yml; on Windows it runs in Git Bash)
# It caught DuckDB 2.0 and a hand-edited manifest; it needs no network beyond PyPI.
set -euo pipefail
PY=${1:-python3}
win() { cygpath -m "$1" 2>/dev/null || echo "$1"; }  # Git Bash on Windows: C:/... paths, which Python reads as well
REPO=$(win "$(cd "$(dirname "$0")/.." && pwd)")
T=$(win "$(mktemp -d)")
trap 'kill $(jobs -p) 2>/dev/null || true; rm -rf "$T" 2>/dev/null || true' EXIT
"$PY" -m venv "$T/env"
E="$T/env/bin"
[ -d "$E" ] || E="$T/env/Scripts"  # a Windows venv keeps its programs in Scripts\
"$E/python" -m pip install -q --upgrade pip build
for d in . snpdata; do  # setuptools leaves build/ in the source folder: removed (it confuses grep)
  "$E/python" -m build -q --wheel --outdir "$T/dist" "$REPO/$d" > "$T/build.log" 2>&1 || { cat "$T/build.log"; exit 1; }
  rm -rf "$REPO/$d/build"
done
WHEEL=$(ls "$T"/dist/salmo_snp-*.whl)
"$E/python" -m pip install -q "salmo-snp[chrombpnet] @ file://$([[ $WHEEL == /* ]] || echo /)$WHEEL"  # step 1's pip line
"$E/python" -m pip install -q --no-deps "$T"/dist/snpdata-*.whl  # only to publish the fixture; its snpscore is the app's
"$E/python" -c "import sys, duckdb, django, numpy, onnxruntime; print('python', sys.version.split()[0], '| duckdb', duckdb.__version__, '| django', django.get_version(), '| onnxruntime', onnxruntime.__version__)"

cd "$T"  # the published data folder, made from the fixture as snpdata publish makes the real one
F="$REPO/snpdata/tests/fixture"
REL=$("$E/python" -c "from snpportal.serve import RELEASE; print(RELEASE)")  # the release this version expects
"$E/python" -c "from snpdata import build, publish; publish(build('$REPO/snpdata/layers.yaml', '$F', 'build/$REL'), 'site', '$REPO/snpdata/layers.yaml', '$F')" > /dev/null

export SALMO_SNP_HOME="$T/home" SALMO_SNP_DATA_URL="$T/site"
"$E/salmo-snp" download  # step 2
"$E/salmo-snp" serve --port 8765 > "$T/serve.log" 2>&1 &
for _ in $(seq 60); do curl -fs -o /dev/null http://127.0.0.1:8765/snp/ && break; sleep 1; done
if grep -q "downloading release" "$T/serve.log"; then echo "serve downloaded a release download had fetched"; exit 1; fi
for page in /snp/ /snp/known-loci/ "/snp/locus/?r=25:28980000-29020000&open=genes" /snp/help/ /static/snpportal/portal.css; do
  code=$(curl -s -o /dev/null -w "%{http_code}" "http://127.0.0.1:8765$page")
  echo "$code $page"
  [ "$code" = 200 ] || { cat "$T/serve.log"; exit 1; }
done
curl -fs -o "$T/score.html" http://127.0.0.1:8765/snp/  # (not piped into grep -q: with pipefail that races)
grep -q "Running locally: results stay in" "$T/score.html" || { echo "the Score page doesn't say it is local"; exit 1; }
# score a pasted list through the portal's job queue, as a user would
curl -fs -c "$T/cookies" -o /dev/null http://127.0.0.1:8765/snp/
token=$(awk '/csrftoken/ {print $7}' "$T/cookies")
curl -fs -b "$T/cookies" -H "Referer: http://127.0.0.1:8765/snp/" -o /dev/null \
  --data-urlencode "csrfmiddlewaretoken=$token" --data-urlencode $'paste=25 28996360 C T\n9 23837450' http://127.0.0.1:8765/snp/
for _ in $(seq 60); do
  state=$(cat "$T"/home/results/*/job.json 2>/dev/null | "$E/python" -c "import json, sys; print(json.load(sys.stdin)['state'])" 2>/dev/null || true)
  [ "$state" = done ] || [ "$state" = failed ] && break
  sleep 1
done
echo "portal job: $state"
[ "$state" = done ] || { cat "$T/serve.log"; exit 1; }
"$E/snpscore" annotate "$F/snps.vcf" --release "$T/home/releases/$REL" -o "$T/out.tsv"
"$E/salmo-snp" info | tee "$T/info.txt"
if grep -q "snpscore unknown" "$T/info.txt"; then echo "snpscore's version is unknown in the app's install"; exit 1; fi
echo "user install: ok"
