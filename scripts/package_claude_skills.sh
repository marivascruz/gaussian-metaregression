#!/usr/bin/env bash
set -euo pipefail

# Package each Claude Skill into a standalone .zip archive ready for
# Claude.ai / Claude Desktop (Settings -> Capabilities -> Skills).
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DIST_DIR="${ROOT_DIR}/dist/skills"
mkdir -p "${DIST_DIR}"

for skill_dir in "${ROOT_DIR}"/skills/*; do
  if [[ -d "${skill_dir}" && -f "${skill_dir}/SKILL.md" ]]; then
    skill_name="$(basename "${skill_dir}")"
    zip_out="${DIST_DIR}/${skill_name}.zip"
    rm -f "${zip_out}"
    (cd "${ROOT_DIR}/skills" && zip -rq "${zip_out}" "${skill_name}")
    echo "Packaged ${zip_out}"
  fi
done
