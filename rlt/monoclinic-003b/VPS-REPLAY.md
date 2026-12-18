# Separate-machine (VPS) replay instructions

These steps are for the project owner to run on a machine they control. **No VPS replay has been performed as part of 003A or 003B.** The 003A replay ran in Anthropic's cloud container and used a Mathlib binary cache.

Tested target: Debian 12 / Ubuntu 22.04+, x86_64, about 8 GB RAM and 20 GB free disk.

## 0. Set the release commit

Take the commit hash from the release announcement (the final 003B commit). The SHA256SUMS of this directory has to match it, and step 2 checks that.

```bash
export RELEASE=<40-character 003B release commit>
```

## 1. System packages and toolchains

```bash
set -euo pipefail
sudo apt-get update
sudo apt-get install -y git curl python3 python3-venv poppler-utils \
  texlive-latex-recommended texlive-latex-extra texlive-fonts-recommended lmodern
curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh \
  | sh -s -- -y --default-toolchain none
source "$HOME/.elan/env"
elan toolchain install leanprover/lean4:v4.19.0
```

## 2. Full clone and editorial acceptance

Do **not** use `--depth`. The Lean replay needs history back to the 002A commit.

```bash
git clone -b rlt-monoclinic-003b-outreach-release \
  https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git evans-003b
cd evans-003b
git checkout --detach "$RELEASE"
test "$(git rev-parse HEAD)" = "$RELEASE"
python3 -m venv ../evans-env
source ../evans-env/bin/activate
python3 -m pip install sympy==1.14.0
mkdir -p ../vps-results
bash rlt/monoclinic-003b/acceptance.sh --full --links --out ../vps-results
```

Expected: `OVERALL VERIFIED_PASS`, with R18–R20 passing and only R21 NOT_RUN.

R08 (byte-identical PDF) depends on the TeX Live version. If it fails on its own, that is non-blocking: R07 and R09 still establish that the note compiles to two pages.

## 3. Full Lean replay of 002A–002I

Choose one option.

**Option A — most independent.** Compile Mathlib from source. This takes several hours.

```bash
bash rlt/evans/replay.sh --all 2>&1 | tee ../vps-results/replay-all.log
```

**Option B — faster.** Use the Mathlib binary cache, as the 003A replay did.

```bash
export EVANS_PACKAGES="$HOME/evans-packages"
mkdir -p "$EVANS_PACKAGES"
scratch=$(mktemp -d)
git clone --quiet --no-local . "$scratch/src"
git -C "$scratch/src" switch --quiet --detach 33a481ee7f978968c83fe0db9c82b553905501b8
mkdir -p "$scratch/src/rlt/monoclinic-002i/.lake"
ln -s "$EVANS_PACKAGES" "$scratch/src/rlt/monoclinic-002i/.lake/packages"
(cd "$scratch/src/rlt/monoclinic-002i" && lake env true && lake exe cache get)
bash rlt/evans/replay.sh --all 2>&1 | tee ../vps-results/replay-all.log
```

Expected final lines:

```
PASS 7 declarations, 3 rejected mutations
PASS 21 exact checks including 4 mutations
Recorded declarations across 002A–I: 190
PASS acceptance stages abcdefghi at 33a481ee7f978968c83fe0db9c82b553905501b8
```

## 4. Optional: the 003A independent Lean controls

`replay.sh` prints `Replay directory: <dir>`. Using that directory:

```bash
bash rlt/monoclinic-003a/scripts/lean_controls.sh <dir>/src/rlt/monoclinic-002i \
  2>&1 | tee ../vps-results/lean-controls.log
```

Expected: `PASS all 003A Lean controls`.

## 5. Record

Keep `../vps-results/` (`release-results.json`, `replay-all.log`, `lean-controls.log`) together with the output of `uname -a`, `lean --version` (via `elan run leanprover/lean4:v4.19.0 lean --version`) and `pdflatex --version`. Until these logs exist from your own machine, describe the separate-machine replay as **NOT_RUN**.
