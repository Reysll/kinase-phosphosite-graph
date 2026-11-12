#!/usr/bin/env bash
# Two-pass build of thesis/build/thesis.pdf (see FORMAT_CHECK.md, Rebuilding).
set -e
PY=.venv312/Scripts/python
$PY -m thesis.build.build_docx
$PY -c "from docx2pdf import convert; convert('thesis/build/thesis.docx','thesis/build/thesis.pdf')"
$PY -m thesis.build.index_pages
$PY -m thesis.build.build_docx
$PY -c "from docx2pdf import convert; convert('thesis/build/thesis.docx','thesis/build/thesis.pdf')"
$PY -m thesis.build.index_pages
