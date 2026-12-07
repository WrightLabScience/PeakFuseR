#!/usr/bin/env bash
# Runs the worked example. Pass an output directory, or leave it to a temporary one.
set -e
cd "$(dirname "$0")/.."
Rscript examples/run_example.R "$@"
