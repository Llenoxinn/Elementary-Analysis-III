# MATH 55 – Third Long Exam reviewer

**Scope (official):** the program's review deck `Official Review/M55 - 8 Practice Problems.pdf`
lists six topics: Line Integrals (incl. FTLI), Green's Theorem, Curl & Divergence,
Parametric Surfaces, Stokes' Theorem, Divergence Theorem.

**Use `Lecture Notes 02.pdf`**, the one reviewer, built from the official review deck.
It focuses on solving. For each of the six topics: theory, every official example re-solved
step by step in the slides' own method, then a practice set modelled on those examples
(41 problems), an answer key, and full solutions. The official *Which method should we use?*
set (fully evaluated) is a supplement, followed by slide typos and common mistakes.
Answers checked by `src/lecture-notes-02/verify.py` (`py -3.13 verify.py`, SymPy, 122 checks).

`Group Reporting Slides/` holds the student group slides, kept only as extra reading.

## Source layout

```
src/
├── build.ps1                 # builds the reviewer and copies the PDF here
├── shared/
│   ├── preamble.tex          # common look (matches 2nd Long Exam reviewers)
│   └── m55plot.py            # common matplotlib style for figures
└── lecture-notes-02/
    ├── lecture-notes-02.tex  # main file: \input's the sections in order
    ├── sections/             # NN-topic.tex = theory + official examples,
    │                         # NNp-*-practice.tex = practice set + solutions
    └── verify.py             # SymPy check of every answer
```

## Building

Needs a TeX distribution with `latexmk` (MiKTeX or TeX Live). From this folder:

```powershell
powershell -ExecutionPolicy Bypass -File .\src\build.ps1
```

or by hand, from `src/lecture-notes-02/`: `latexmk -pdf -outdir=build lecture-notes-02.tex`.
