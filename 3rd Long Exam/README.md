# MATH 55 – Third Long Exam reviewer

**Scope (official):** the program's review deck `Official Review/M55 - 8 Practice Problems.pdf`
lists six topics: Line Integrals (incl. FTLI), Green's Theorem, Curl & Divergence,
Parametric Surfaces, Stokes' Theorem, Divergence Theorem.

**Use `Lecture Notes 02.pdf`**, the one reviewer. It opens with a toolkit chapter (how to
find bounds, parametrize curves and surfaces, take cross products, standard integrals).
Then, for each of the six topics: theory, the group reporting slides' step-by-step solving
process, every official example and the group slides' worked examples solved in full (every
bound and parametrization explained, no skipped integrals), then a practice set (41 problems),
each followed by its full solution. Chapter 8 is the official *Which method should we use?*
set (method card, then a full solution written the way the official slides solve problems).
Every example of the course module (`Official Review/Module 6 - Vector Calculus II.pdf`,
Examples 6.1.2–6.6.2) is solved in full and labelled "Module Example"; the module's typos
are listed in Chapter 10. Chapter 9 has
12 predicted multi-part exam problems (a)(b)(c)…, each followed by its full solution in the
same official style. No shortcuts anywhere: every solution is the full method. Chapter 10: slide
typos and common mistakes. Answers checked by `src/lecture-notes-02/verify.py`
(`py -3.13 verify.py`, SymPy, 245 checks). The Stokes chapter follows the group reporting slides
(D-StokesTheorem) slide by slide; every practice problem is followed directly by its full
solution. Balls and spheres are solved without
spherical coordinates (thin shells, sphere as a graph); the φ versions are alternatives.

`Group Reporting Slides/` holds the student group slides the solving process is taken from.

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
