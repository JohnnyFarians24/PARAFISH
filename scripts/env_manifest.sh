#!/usr/bin/env bash
# Prints the exact environment of the PARAFISH image: every Conda package (URL and md5),
# every pip package (pip freeze --all) and the version each tool reports. CI regenerates
# it inside the freshly built image and compares it with docker/env-manifest.txt:
#   docker run --rm parafish:ci bash /app/scripts/env_manifest.sh > docker/env-manifest.txt
#
# Every section is sorted, and nothing that changes between two builds of the same
# commit (dates, sizes, paths of the build) is printed.

set -euo pipefail

cat <<'EOF'
# Environment manifest of the PARAFISH Docker image, written by scripts/env_manifest.sh.
# The docker-validation workflow regenerates it inside the image it builds and fails on any
# difference. Whenever conda-lock.yml or requirements.lock changes, regenerate this file
# with the script inside the new image and commit it in the same pull request.
EOF

echo
echo "## Conda packages (URL#md5)"
# conda-meta records the URL and md5 of each installed package: the same information as
# `micromamba list --explicit --md5`, read directly so the format does not depend on the
# micromamba release.
python - <<'PY'
import json, pathlib, sys

lines = []
for record in pathlib.Path(sys.prefix, "conda-meta").glob("*.json"):
    meta = json.loads(record.read_text(encoding="utf-8"))
    lines.append(f"{meta['url']}#{meta['md5']}")
print("\n".join(sorted(lines)))
PY

echo
echo "## pip packages (pip freeze --all)"
pip freeze --all 2>/dev/null | LC_ALL=C sort -f

echo
echo "## Tool versions"
# The same commands as the "Tool versions inside the image" step of docker.yml, with two
# exceptions: vsearch also prints the RAM and cores of the machine, which are cut off, and
# `ls -l /opt/Trimmomatic/` prints the build time of the links, so the JAR is named instead.
{
  echo "python: $(python --version 2>&1)"
  echo "fastqc: $(fastqc --version 2>&1 | head -1)"
  echo "vsearch: $(vsearch --version 2>&1 | head -1 | cut -d, -f1)"
  echo "cutadapt: $(cutadapt --version 2>&1)"
  echo "mafft: $(mafft --version 2>&1 | head -1)"
  echo "raxml-ng: $(raxml-ng --version 2>&1 | grep -m1 RAxML)"
  echo "blastn: $(blastn -version 2>&1 | head -1)"
  echo "pear: $(pear -h 2>&1 | grep -m1 -i "PEAR v")"
  echo "FastTree: $(FastTree </dev/null 2>&1 | head -1)"
  echo "java: $(java -version 2>&1 | head -1)"
  echo "dada2: $(Rscript -e "cat(as.character(packageVersion(\"dada2\")))" 2>&1)"
  echo "trimmomatic jar: $(basename "$(readlink -f "${TRIMMOMATIC_JAR_PATH:-/opt/Trimmomatic/trimmomatic.jar}")") $(java -jar "${TRIMMOMATIC_JAR_PATH:-/opt/Trimmomatic/trimmomatic.jar}" -version 2>&1)"
  python -c "import dash, skbio, pandas; print('dash', dash.__version__, '| scikit-bio', skbio.__version__, '| pandas', pandas.__version__)"
} | LC_ALL=C sort -f
