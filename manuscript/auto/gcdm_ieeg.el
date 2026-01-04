;; -*- lexical-binding: t; -*-

(TeX-add-style-hook
 "gcdm_ieeg"
 (lambda ()
   (TeX-add-to-alist 'LaTeX-provided-class-options
                     '(("article" "a4paper" "11pt")))
   (TeX-add-to-alist 'LaTeX-provided-package-options
                     '(("eurosym" "") ("setspace" "onehalfspacing") ("authblk" "") ("pgf" "") ("xcolor" "") ("mathtools" "") ("inputenc" "utf8") ("color" "") ("calrsfs" "") ("amsfonts" "") ("amssymb" "") ("amsmath" "") ("amsthm" "") ("cellspace" "") ("caption" "") ("listings" "") ("babel" "english") ("biblatex" "style=apa") ("geometry" "top=2cm" "bottom=2.2cm" "left=3cm" "right=3cm") ("hyperref" "breaklinks=true" "colorlinks=true" "linkcolor=blue" "citecolor=blue" "filecolor=blue" "urlcolor=blue")))
   (add-to-list 'LaTeX-verbatim-environments-local "lstlisting")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "href")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "hyperimage")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "hyperbaseurl")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "nolinkurl")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "url")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "path")
   (add-to-list 'LaTeX-verbatim-macros-with-braces-local "lstinline")
   (add-to-list 'LaTeX-verbatim-macros-with-delims-local "path")
   (add-to-list 'LaTeX-verbatim-macros-with-delims-local "lstinline")
   (TeX-run-style-hooks
    "latex2e"
    "article"
    "art11"
    "eurosym"
    "setspace"
    "authblk"
    "pgf"
    "xcolor"
    "mathtools"
    "amsmath"
    "amssymb"
    "inputenc"
    "color"
    "calrsfs"
    "amsfonts"
    "amsthm"
    "cellspace"
    "caption"
    "listings"
    "babel"
    "biblatex"
    "geometry"
    "hyperref")
   (TeX-add-symbols
    '("poscite" 1)
    "R"
    "E"
    "Var"
    "Cov"
    "dd"
    "RT"
    "sgn"
    "bigO")
   (LaTeX-add-labels
    "sec:theory"
    "eq:x"
    "eq:lit"
    "eq:gcdm"
    "eq:qv"
    "eq:WK_Hz"
    "eq:SX_Hz"
    "eq:SY_LIT_Hz"
    "eq:SY_GCDM_Hz"
    "sec:qv"
    "sec:results_qv"
    "fig:qv_slopes"
    "fig:qv_signature"
    "tab:binom_tests"
    "sec:PSD"
    "eq:minwin"
    "eq:loglog_fit"
    "sec:bands"
    "eq:bands"
    "fig:psd_norm_all"
    "tab:alpha_slopes_all")
   (LaTeX-add-environments
    '("proof" LaTeX-env-args ["argument"] 0))
   (LaTeX-add-bibliographies
    "~/thib/projects/tools/bib_thib_zotero")
   (LaTeX-add-amsthm-newtheorems
    "definition"
    "axiom"
    "theorem"
    "proposition"
    "remark"))
 :latex)

