#!/usr/bin/env bash
set -e
WARN=~/setup-warnings.txt
rm -f "$WARN"

# 1. Bioinformatics tools and R from apt.
# Each package is installed separately, so one missing package does not stop the setup.
sudo apt-get update
APT_PKGS="file python3-venv python3-dev build-essential samtools bcftools tabix bedtools plink1.9 plink2 r-base r-cran-data.table r-cran-ggplot2 r-cran-testthat"
for p in $APT_PKGS; do
  sudo DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "$p" \
    || echo "apt: could not install $p" >> "$WARN"
done

# PLINK 1.9 is installed as "plink1.9". Make "plink" point to it.
if [ -x /usr/bin/plink1.9 ]; then sudo ln -sf /usr/bin/plink1.9 /usr/local/bin/plink; fi

# bcftools liftover plugin (from the "score" plugins, https://github.com/freeseek/score).
# It is not in the apt package, so build it against the installed bcftools and htslib.
install_liftover() {
  local v dir tmp
  v=$(bcftools --version | head -1 | awk '{print $2}') &&
  dir=$(dirname "$(dpkg -L bcftools | grep '/bcftools/.*\.so$' | head -1)") &&
  tmp=$(mktemp -d) &&
  sudo DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    build-essential libhts-dev zlib1g-dev libbz2-dev liblzma-dev libgsl-dev &&
  curl -fsSL "https://github.com/samtools/bcftools/releases/download/$v/bcftools-$v.tar.bz2" \
    | tar -xj -C "$tmp" &&
  curl -fsSL https://raw.githubusercontent.com/freeseek/score/master/liftover.c \
    -o "$tmp/bcftools-$v/plugins/liftover.c" &&
  (cd "$tmp/bcftools-$v" && ./configure --with-htslib=system && make plugins/liftover.so) &&
  sudo install -m 0755 "$tmp/bcftools-$v/plugins/liftover.so" "$dir/" &&
  rm -rf "$tmp" &&
  bcftools plugin -l | grep -qx liftover
}
install_liftover || echo "bcftools: could not install the liftover plugin" >> "$WARN"

# UCSC liftOver is a separate executable used by the workshop's BED workflows.
install_ucsc_liftover() (
  set -e
  if [ "$(uname -m)" != x86_64 ]; then
    echo "UCSC liftOver: unsupported architecture $(uname -m)" >&2
    exit 1
  fi
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' EXIT
  curl -fsSL https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver -o "$tmp/liftOver"
  chmod 0755 "$tmp/liftOver"
  # liftOver prints its usage and exits nonzero when invoked without arguments.
  "$tmp/liftOver" > "$tmp/usage" 2>&1 || true
  grep -q 'liftOver - Move' "$tmp/usage"
  sudo install -m 0755 "$tmp/liftOver" /usr/local/bin/liftOver
)
install_ucsc_liftover || echo "UCSC liftOver: installation failed" >> "$WARN"

# 2. R package from CRAN
sudo Rscript -e 'install.packages("qqman", repos = "https://cloud.r-project.org")' \
  || echo "R: could not install qqman" >> "$WARN"

# 3. Python packages in a virtual environment (on PATH, see devcontainer.json)
python3 -m venv ~/.venv
~/.venv/bin/pip install --upgrade pip
~/.venv/bin/pip install numpy scipy pandas statsmodels scikit-learn matplotlib seaborn jupyterlab
~/.venv/bin/pip install pytest pysam || echo "pip: could not install pytest and/or pysam" >> "$WARN"
~/.venv/bin/pip install CrossMap || echo "pip: could not install CrossMap" >> "$WARN"

# 4. Coding agents (CLI)
npm install -g @anthropic-ai/claude-code @openai/codex opencode-ai \
  || echo "npm: could not install coding agents" >> "$WARN"

# 5. Clone workshop materials alongside the participant's own work.
workspace_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
materials_dir="$workspace_dir/OBiWoW-2026-responsible-ai"
if [ -e "$materials_dir" ]; then
  if [ ! -d "$materials_dir/.git" ]; then
    echo "workshop materials: $materials_dir exists but is not a Git clone; left untouched" >> "$WARN"
  fi
else
  GIT_TERMINAL_PROMPT=0 git clone https://github.com/ofrei-lab/OBiWoW-2026-responsible-ai.git "$materials_dir" \
    || echo "workshop materials: clone failed; see README for manual setup" >> "$WARN"
fi

if [ -f "$WARN" ]; then
  echo "Setup finished with warnings:"; cat "$WARN"
else
  echo "Setup finished without warnings."
fi
