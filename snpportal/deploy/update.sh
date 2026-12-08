#!/usr/bin/env bash
# Update the NREC demo to a commit of origin/main. GitHub Actions' deploy workflow (run when G asks) runs it over SSH
# after the tests pass (the deploy key's authorized_keys line forces this script, so that key can do nothing else);
# nrec.sh runs it too.
# After installing, deploy/species.sh fetches the releases this code names (serve.py RELEASE, and RELEASES: rainbow
# trout) that the VM doesn't hold yet, from salmobase (serve.py DATA_URL): the portal's species bar then offers them.
# It also replaces a stale public pool (after a change to weights.yaml or snpscore) with the one published beside its
# release when that fits this code (G, 2026-12-08); only the pools still stale are left to the deploy workflow.
# `release <version>` takes such a release as a tar on stdin instead (the species-data workflow builds and sends it).
# The commit comes in SSH_ORIGINAL_COMMAND (or $1); anything that is not a commit on origin/main means origin/main.
# If the portal doesn't answer after the restart, it goes back to the previous commit and fails.
# The steps after the checkout (packages, releases, static files, restart) are run from the commit just checked out
# (UPDATE_STEPS, below), so a change to them takes effect in the deploy that brings it. Until 2026-11-25 this file ran
# as it was before the checkout, and such a change needed a second deploy.
# `pool [version]` instead takes a public pool (pool.parquet and background.json, a .tar.gz on stdin) that the deploy
# workflow built for the code installed here: the VM's 2 GB RAM can't build one. It replaces that release's pool (the
# default release's without a version; another species' in /srv/snpportal/releases/<version>) only if
# snpscore.pool.stale says it fits the release, weights.yaml and snpscore.
# `image [version]` runs the portal from its Docker image instead (G, 2026-11-26: "set up the deploy to NREC to copy
# now the docker image to set up there, and to copy the release from salmobase"): the image published in salmobase's
# datafiles (docker/latest.json names the newest; deploy/publish_image.sh puts it there), checked against its sha256
# and loaded (deploy/image.sh); the checkout moves to the tag v<version>, whose species.sh fetches the releases that
# version names from salmobase; then the container takes 127.0.0.1:8000 from the checkout's gunicorn, reading this
# VM's folders and settings (env), and Caddy is left as it is. It never builds a pool here (SNPPORTAL_POOL_BUILD=0):
# the workflow sends stale ones as before. If it does not answer, the checkout's portal comes back and this fails;
# a deploy of a commit (the default) goes back to the checkout's portal. Docker is installed once by nrec.sh (DOCKER=1).
set -euo pipefail
ROOT=${SNPPORTAL_ROOT:-/srv/snpportal}  # another root only in the test (snpportal/tests/test_deploy.py)
cd "$ROOT/salmo-snp"
export GIT_SSH_COMMAND="ssh -i $HOME/.ssh/salmo_snp_read -o IdentitiesOnly=yes"
want=${SSH_ORIGINAL_COMMAND:-${1:-}}
before=$(git rev-parse HEAD 2>/dev/null || true)
release=$ROOT/release

stale() {  # whether the pool of the release in folder $1 is stale for the code installed here
  ! "$ROOT/venv/bin/python" -c 'import sys; from snpscore.pool import stale; sys.exit(stale(sys.argv[1]))' "$1"
}

version() {  # the version of the release in folder $1
  "$ROOT/venv/bin/python" -c 'import json, sys; print(json.load(open(sys.argv[1] + "/manifest.json"))["version"])' "$1"
}

DOCKER=(docker)
command -v docker >/dev/null && ! docker info >/dev/null 2>&1 && DOCKER=(sudo docker)  # not in the docker group yet

container() {  # whether the portal runs from the Docker image (update.sh image)
  command -v docker >/dev/null && [ -n "$("${DOCKER[@]}" ps -q -f name='^snp$' 2>/dev/null)" ]
}

answers() {  # restart the portal (the container, when it runs; else the checkout's gunicorn); succeed when it answers
  if container; then "${DOCKER[@]}" restart snp >/dev/null; else sudo systemctl restart snpportal; fi
  answering
}

answering() {  # succeed when the portal answers
  host=$(sed -n 's/^DJANGO_ALLOWED_HOSTS=\([^,]*\).*/\1/p' "$ROOT/env")
  for _ in $(seq 20); do
    sleep 2
    code=$(curl -s -o /dev/null -w "%{http_code}" -H "Host: $host" -H "X-Forwarded-Proto: https" http://127.0.0.1:8000/snp/ || true)
    [ "$code" = 200 ] && return 0
  done
  return 1
}

if [ -n "${UPDATE_STEPS:-}" ]; then  # the steps of the commit that `install` (below) has just checked out
  # the newest versions the packages allow (security fixes arrive with each deploy)
  # chrombpnet: numpy and onnxruntime, so that the card's Predict button runs the model here (about 150 MB while it runs)
  "$ROOT/venv/bin/pip" install -q --upgrade --upgrade-strategy eager gunicorn -e snpscore -e "snpportal[chrombpnet]"
  # The public pool is never built here: the VM's 2 GB RAM can't, and trying swapped for 17 min until the SSH session
  # dropped (2026-11-06). species.sh takes a stale one's replacement from salmobase when one published there fits;
  # the deploy workflow builds and sends (`pool` below) each that a line here still says is stale.
  bash snpportal/deploy/species.sh || true  # the releases this code names, fetched once from salmobase, and pools
  for r in "$release" "$ROOT"/releases/*; do  # every species' pool: the workflow reads these lines
    [ -f "$r/manifest.json" ] || continue
    if stale "$r"; then echo "the public pool is stale: $(version "$r") (new weights.yaml or snpscore)" >&2; fi
  done
  (set -a && . "$ROOT/env" && cd snpportal && "$ROOT/venv/bin/python" manage.py collectstatic --noinput -v 0)
  if container; then  # back from the image: the checkout's gunicorn serves again
    "${DOCKER[@]}" rm -f snp >/dev/null
    sudo systemctl enable -q snpportal || true
  fi
  answers
  exit
fi

if [[ $want == image || $want == image\ * ]]; then
  command -v docker >/dev/null && "${DOCKER[@]}" info >/dev/null 2>&1 ||
    { echo "Docker is not installed on this VM: run deploy/nrec.sh once with DOCKER=1 (G's Mac)" >&2; exit 1; }
  base=$(sed -n 's/^DATA_URL = "\([^"]*\)".*/\1/p' snpportal/snpportal/serve.py)/docker
  v=${want#image}
  v=${v# }
  [ -n "$v" ] || v=$(curl -fsSL "$base/latest.json" | "$ROOT/venv/bin/python" -c 'import json, sys; print(json.load(sys.stdin)["version"])')
  [[ $v =~ ^[0-9A-Za-z._-]+$ ]] || { echo "no image version: is one published in $base?" >&2; exit 1; }
  git fetch -q origin "refs/tags/v$v:refs/tags/v$v" && git checkout -q --force --detach "v$v" ||
    { echo "no tag v$v on GitHub: the image's releases can't be named" >&2; exit 1; }
  "${DOCKER[@]}" image inspect "salmo-snp:$v" >/dev/null 2>&1 || sh snpportal/deploy/image.sh load "$base/salmo-snp-$v.docker.tar.gz"
  bash snpportal/deploy/species.sh || true  # the releases this version names, from salmobase
  for r in "$release" "$ROOT"/releases/*; do  # the workflow builds and sends stale pools, as for the checkout
    [ -f "$r/manifest.json" ] || continue
    if stale "$r"; then echo "the public pool is stale: $(version "$r") (new weights.yaml or snpscore)" >&2; fi
  done
  # this VM's settings, except the checkout's static folder and settings module (the image has its own)
  grep -v '^DJANGO_STATIC_ROOT=\|^DJANGO_SETTINGS_MODULE=' "$ROOT/env" > "$ROOT/image.env"
  echo "SNPPORTAL_POOL_BUILD=0" >> "$ROOT/image.env"  # 2 GB RAM: never here (2026-11-06)
  chmod 600 "$ROOT/image.env"
  mkdir -p "$ROOT/image"
  sudo systemctl stop snpportal || true
  "${DOCKER[@]}" rm -f snp >/dev/null 2>&1 || true
  "${DOCKER[@]}" run -d --name snp --restart unless-stopped --user "$(id -u):$(id -g)" --env-file "$ROOT/image.env" \
    -e SNPPORTAL_DATA="$ROOT/image" -v "$ROOT:$ROOT" -p 127.0.0.1:8000:8000 "salmo-snp:$v" >/dev/null
  if answering; then
    sudo systemctl disable -q snpportal || true  # a reboot starts the container (--restart), not the checkout's gunicorn
    echo "deployed the image salmo-snp:$v"
    exit 0
  fi
  echo "the image salmo-snp:$v did not answer: back to the checkout's portal" >&2
  "${DOCKER[@]}" logs --tail 20 snp >&2 || true
  "${DOCKER[@]}" rm -f snp >/dev/null 2>&1 || true
  sudo systemctl start snpportal || true
  exit 1
fi

if [[ $want == release\ * ]]; then  # `release <version>`: another species' release as a tar on stdin (species.sh)
  bash snpportal/deploy/species.sh stdin "${want#release }" || exit 1
  answers || { echo "the portal did not answer after the new release" >&2; exit 1; }
  exit 0
fi

if [[ $want == pool || $want == pool\ * ]]; then
  v=${want#pool}
  v=${v# }
  if [[ $v =~ ^[A-Za-z0-9._-]+$ ]] && [ -f "$ROOT/releases/$v/manifest.json" ]; then
    release=$ROOT/releases/$v
  elif [ -n "$v" ] && [ "$v" != "$(version "$release")" ]; then
    echo "no release '$v' here: the pool was not installed" >&2
    exit 1
  fi
  new=$(mktemp -d "$release/.pool-XXXXXX")
  trap 'rm -rf "$new" "$release/pool.previous"' EXIT
  tar -xzf - -C "$new" --no-same-owner pool.parquet background.json
  chmod 755 "$new" && chmod 644 "$new"/*
  rm -rf "$release/pool.previous"
  [ -d "$release/pool" ] && mv "$release/pool" "$release/pool.previous"
  mv "$new" "$release/pool"
  if stale "$release"; then
    rm -rf "$release/pool" && [ -d "$release/pool.previous" ] && mv "$release/pool.previous" "$release/pool"
    echo "the pool sent doesn't fit this release, weights.yaml and snpscore: the old one is kept" >&2
    exit 1
  fi
  answers || { echo "the portal did not answer after the new pool" >&2; exit 1; }
  echo "public pool of $(version "$release") updated: $(sed -n 's/.*"created": "\([^"]*\)".*/\1/p' "$release/pool/background.json")"
  exit 0
fi

git fetch -q origin main
if [[ ! $want =~ ^[0-9a-f]{40}$ ]] || ! git merge-base --is-ancestor "$want" origin/main 2>/dev/null; then
  want=$(git rev-parse origin/main)
fi

install() {  # check out $1, then its own steps (UPDATE_STEPS, above): packages, releases, static files, restart.
  # Succeeds only when the portal answers. A commit from before 2026-11-25 has no such steps: its update.sh then
  # deploys the commit it is given, which is the same thing.
  git checkout -q --force --detach "$1" && SSH_ORIGINAL_COMMAND=$1 UPDATE_STEPS=1 bash snpportal/deploy/update.sh
}

if install "$want"; then
  echo "deployed $(git log -1 --format='%h %s')"
else
  echo "the portal did not answer at $want; back to ${before:-nothing}" >&2
  [ -n "$before" ] && install "$before" || true
  exit 1
fi
