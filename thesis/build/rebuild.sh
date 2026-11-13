#!/usr/bin/env bash
# Three-pass build of thesis/build/thesis.pdf. Each pass reads the previous
# PDF through index_pages (caption and heading pages, front-matter lengths,
# table splits, counts for the abstract), so the third pass is stable.
set -e
PY=.venv312/Scripts/python
for pass in 1 2 3; do
  $PY -m thesis.build.build_docx
  $PY -c "from docx2pdf import convert; convert('thesis/build/thesis.docx','thesis/build/thesis.pdf')"
  $PY -m thesis.build.index_pages
done
