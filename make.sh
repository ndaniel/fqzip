#!/usr/bin/env bash
# Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>
#
# Build fqzip. The program is then target/release/fqzip in this folder.
#
# usage: make.sh [test | clean]
#   (nothing)  build
#   test       build, then run the unit tests and scripts/tests.sh
#   clean      remove everything that was built
#
# Needs Rust with cargo (1.75 or newer), and for the packages it compiles a
# C compiler and cmake. The options of the build are in Cargo.toml and in
# .cargo/config.toml.
set -eu
cd "$(dirname "$0")"

command -v cargo > /dev/null || { echo "make.sh: cargo not found; install Rust (https://rustup.rs)" >&2; exit 1; }

case "${1:-}" in
  "")
    cargo build --release
    ;;
  test)
    cargo build --release
    cargo test --release
    scripts/tests.sh
    ;;
  clean)
    cargo clean
    exit 0
    ;;
  *)
    echo "usage: make.sh [test | clean]" >&2
    exit 1
    ;;
esac
echo "built: $PWD/target/release/fqzip"
