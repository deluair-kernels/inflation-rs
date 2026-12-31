#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
  echo "Hosted workflows are forbidden" >&2
  exit 1
fi
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  artifacts=$(git ls-files -- .status .prompt.txt .runner.sh .run.log .events.jsonl .last.md '*.DONE' '*.log' '*.dta' 'target/*' '*/target/*' '__pycache__/*' '*/__pycache__/*' '.github/workflows/*.yml' '.github/workflows/*.yaml')
  if [[ -n "$artifacts" ]]; then
    printf 'Forbidden tracked files\n%s\n' "$artifacts" >&2
    exit 1
  fi
fi
export RUSTFLAGS="-C target-cpu=native"
cpu_flag="-mcpu=native"
case "$(uname -m)" in
  x86_64|i?86) cpu_flag="-march=native" ;;
esac
flags=(-std=c11 -Wall -Wextra -Werror -O3 "$cpu_flag" -pthread)
export BENCH_CFLAGS="${flags[*]}"
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo build --workspace --release --locked
cargo test --workspace --release --locked
clang "${flags[@]}" benchmarks/reference.c -lm -o target/reference
python="${PYTHON:-/tmp/sota-venv/bin/python}"
if [[ ! -x "$python" ]]; then python=python3; fi
"$python" -I benchmarks/check.py "$@"
