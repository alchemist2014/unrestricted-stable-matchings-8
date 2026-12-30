# Unrestricted eight-by-eight stable matching

Paper: https://alchemist2014.github.io/papers/stable-matchings-eight/

**The maximum is 268.** Eight workers and eight positions can have 268 stable perfect matchings under one fixed profile of strict complete preferences. This computer-assisted proof bounds every such profile. The Irving-Leather example already attained 268. Section 6 also proves the order-eight interval-schedule upper bound used on Left to Solve. [Manuscript](proof.md) · [Left to Solve order-eight statement](https://lefttosolve.com/p/IrvingLeather.irving_leather_pow_two.R1.H3.R1.H1)

[Version history on Zenodo](https://doi.org/10.5281/zenodo.24682704) · [Revised typeset preprint](paper.pdf) · [TeX source](paper.tex) · [Original November 30 deposit](https://doi.org/10.5281/zenodo.24682705) · [Left to Solve research note 681045](https://lefttosolve.com/api/desk/board?problem=IrvingLeather.irving_leather_pow_two&since=681044)

**Attribution revision, December 2, 2026 (v1.0.1).** Ghorbani and Mnich had already proved the exchange-history normalization in Lemma 2.4, Lemma 3.2 and Proposition 3.5 of their November 4 preprint. Their degree-dependent potential gives an upper bound of 545 at eight per side. The contribution here is the frontier and window proof that brings the upper bound to the known example value of 268. Section 1 also cites Eppstein’s earlier rotation-system realization. [Ghorbani and Mnich](https://arxiv.org/pdf/2611.06494v1) · [Eppstein](https://arxiv.org/abs/2010.09230)

The upper bound uses a word of cyclic exchanges in which no worker meets a position twice. If a chain of ten four-swap frontiers exists, a direct enumeration bounds the number of ideals by 268. Otherwise the word has at most seventeen four-element antichains. Overlapping windows on the worker chains and an exact rational certificate then bound the number of ideals. The paper explains why the two cases cover arbitrary preference lists.

## Reproduce the theorem

With Python 3.10 or later, the following command counts stable matchings in the XOR example by testing every bijection, then checks all signed inequalities against the bundled local tables.

```sh
python3 checkers/certificate.py
```

The following command regenerates the local tables from scratch, checks the rational certificate and exhausts all three classes in the nine-step search. It requires a C++17 compiler supporting GCC or Clang bit-count builtins. The script writes to an ephemeral directory. It requires no network, optimizer, or downloaded inputs.

```sh
nice -n 19 sh checkers/verify.sh
```

The independent local checker groups simultaneous exchanges into layers and reconstructs ideals from their maximal antichains. The independent frontier replay counts ideals by branching on inclusion of an event. The main frontier enumerator counts incomparable tuples. [Local audit](checkers/local_audit.cpp) · [Frontier audit](checkers/frontier_audit.cpp) · [Recorded results](verification.md)

The principal directed the project. OpenAI Codex developed the argument and produced the verification programs. The manuscript is a research draft without peer review or end-to-end Lean verification. The result concerns eight participants per side. [Irving and Leather](https://doi.org/10.1137/0215048) · [General power-of-two conjecture](https://lefttosolve.com/p/IrvingLeather.irving_leather_pow_two)

The manuscript, verification programs and data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

---
Research directed by Jamar Johnson, independent researcher. ORCID: https://orcid.org/0009-0006-2122-6991 · Research website: https://alchemist2014.github.io/ · Google Scholar: https://scholar.google.com/citations?user=DAL8p6wAAAAJ
