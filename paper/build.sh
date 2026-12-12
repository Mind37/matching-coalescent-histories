#!/bin/sh
set -eu
cd "$(dirname "$0")"
pandoc matching-histories.md --standalone -o matching-histories.tex
tectonic -X compile matching-histories.tex
