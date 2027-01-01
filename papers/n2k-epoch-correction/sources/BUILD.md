# Manuscript sources

Run the following command separately in en/ and zh/ with Tectonic and its standard support files available.

    tectonic -X compile N2K.tex

Alternatively use XeLaTeX and repeat until cross-references settle. The English source uses AASTeX 7.0.2. The Chinese source uses xeCJK with SimSun and SimHei or the Fandol fallback. Font substitution may change pagination. The corresponding Markdown text is in zh/N2K.md. The two sets of six figure PDFs are included. No data analysis is needed to typeset the papers.

Run **python crosscheck.py --manifest** in this directory to compare the table entries, equation identifiers, references and external links across both LaTeX sources and the Chinese Markdown manuscript. Use SHA256SUMS for the source checksums.

The unmodified aastex702.cls is copyright © 2025 American Astronomical Society and is distributed under the [LaTeX Project Public License](https://www.latex-project.org/lppl/lppl-1-3c/), version 1.3c or later. Its original notice is preserved. Data attribution appears in the papers and the release README.
