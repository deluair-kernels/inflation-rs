#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
  echo "Hosted workflows are forbidden" >&2
  exit 1
fi
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  artifacts=$(git ls-files -- .status .prompt.txt .runner.sh .run.log .events.jsonl .last.md '*.DONE' '.github/workflows/*.yml' '.github/workflows/*.yaml')
  if [[ -n "$artifacts" ]]; then
    printf 'Forbidden tracked files\n%s\n' "$artifacts" >&2
    exit 1
  fi
fi
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo build --workspace --release --locked
cargo test --workspace --release --locked
clang -std=c11 -Wall -Wextra -Werror -O3 benchmarks/reference.c -lm -o target/reference
export UV_CACHE_DIR="${UV_CACHE_DIR:-$PWD/target/uv-cache}"
uv run --no-project --python 3.14 --with numpy==2.6.0 --with scipy==1.18.1 python -I benchmarks/check.py
