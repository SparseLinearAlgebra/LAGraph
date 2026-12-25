> [!NOTE]
> **This is a fork of [GraphBLAS/LAGraph](https://github.com/GraphBLAS/LAGraph) implementing FLPQ algorithms.**
> * **Status:** CFPQ tier implemented and tested; RPQ and MCFPQ tiers are planned.
> * **Branch goal:** Implement and benchmark FLPQ algorithms — regular (RPQ), context-free (CFPQ), and multiple context-free (MCFPQ) path queries — on top of LAGraph.
> * The original project documentation is [below](#lagraph).

---

# FLPQ Algorithms

## TL;DR

FLPQ (formal-language-constrained path querying) asks: given a graph whose
edges are labeled with symbols and a formal language L, which pairs of
vertices are connected by a path whose edge labels form a word of L? This
fork implements the CFPQ tier — context-free path queries — as a family of
matrix-based algorithms over SuiteSparse:GraphBLAS: all-pairs reachability,
all-pairs path information, witness-path extraction, and multi-source
reachability, in four input families (WCNF, extended WCNF, RSM, Kronecker).

## Categories

FLPQ algorithms are organized into three tiers by the class of constraint
languages, in increasing expressiveness:

| Tier | Constraint language | Status in this fork |
|---|---|---|
| **RPQ** — regular path queries | regular languages (NFA) | future work (upstream baseline: `LAGraph_RegularPathQuery`) |
| **CFPQ** — context-free path queries | context-free languages (CFG) | **implemented** (below) |
| **MCFPQ** — multiple context-free path queries | multiple context-free languages (MCFG) | future work |

## Implemented algorithms (CFPQ)

All CFPQ algorithms take the graph as sparse adjacency matrices (one per
terminal symbol, or one per grammar symbol in the EWCNF family) and the
language as a grammar (or an equivalent recursive state machine), and
compute, per nonterminal, the vertex pairs connected by a path whose edge
labels derive that nonterminal.

**WCNF family** (classic Weak Chomsky Normal Form):

* `LAGraph_CFL_reachability` — all-pairs CFL reachability, one Boolean matrix per nonterminal [1]
* `LAGraph_CFL_AllPaths` — all-pairs witness-path information per nonterminal (elements are ordered arrays of intermediate vertices; mode 0: prefer + postprocessing, mode 1: direct) [1]
* `LAGraph_CFL_single_path` — one witness path per reachable pair with the minimum derivation tree height, stored as PathIndex information (not the path itself) [1]
* `LAGraph_CFL_extract_single_path` — materialize the witness path(s) from `single_path` output, for a given (start, end, nonterminal) or all pairs via `GrB_INVALID_INDEX` [1]

**EWCNF "adv" family** (extended WCNF, optimized matrix layer, `uint8_t` optimization bitmask):

* `LAGraph_CFL_reachability_advanced` — optimized reachability [1][2]
* `LAGraph_CFL_AllPaths_advanced` — optimized all-pairs path information (two-phase variant) [1][2]

**RSM family** (recursive state machine input):

* `LAGraph_CFL_reachability_RSM` — multi-source reachability via a recursive state machine; the query nonterminal is `rsm->start_nonterminal`, output is a reachable vector
* `LAGraph_CFL_reachability_RSM_blocked` — alternative blocked implementation of the same query (blocked frontier matrices instead of per-configuration boxes)

**Kronecker family** (RSM input, all-pairs):

* `LAGraph_CFL_AllPaths_Kronecker` — all-pairs reachability via the Kronecker product of the RSM and the graph (frontier BFS); despite the `AllPaths_` name, outputs are Boolean reachability relations, not path witnesses; also returns the expanded transition matrix `M_transitions_out` from which concrete paths can be reconstructed [4]
* `LAGraph_CFL_AllPaths_Kronecker_incr` — incremental variant of `AllPaths_Kronecker`: incremental closure update over the accumulated Kronecker product instead of frontier BFS [4]

**Multi-source variants** (several source vertices at once):

* `LAGraph_CFL_reachability_multsrc` — multi-source CFL reachability (WCNF) [3]
* `LAGraph_CFL_reachability_multsrc_advanced` — optimized multi-source CFL reachability (EWCNF) [2][3]

### References

1. Rustam Azimov, "Context-Free Path Querying Using Linear Algebra", dissertation, Saint Petersburg State University, 2022. [[PDF](https://disser.spbu.ru/files/2022/disser_azimov.pdf)]
2. Ilia Muravev and Semyon Grigorev, "FastMatrixCFPQ: an efficient linear-algebra-based approach to CFL-reachability", *International Journal on Software Tools for Technology Transfer*, 2026. [[Springer](https://link.springer.com/article/10.1007/s10009-026-00864-y)]
3. Arseny Terekhov et al., "Multiple-Source Context-Free Path Querying in Terms of Linear Algebra". [[PDF](https://openproceedings.org/2021/conf/edbt/p48.pdf)]
4. Egor Orachev, Ilya Epelbaum, Rustam Azimov, and Semyon Grigorev, "Context-Free Path Querying by Kronecker Product", *Advances in Databases and Information Systems (ADBIS 2020)*, Lecture Notes in Computer Science, Springer, 2020. [[DOI](https://doi.org/10.1007/978-3-030-54832-2_6)]

## Quickstart

**Requires SuiteSparse:GraphBLAS v10.5.3.** Older releases are not sufficient:
v10.3.0 has a bug in `GxB_Matrix_reshape` that makes
`LAGraph_CFL_reachability_RSM` silently produce wrong results (it misses
deeply nested paths in recursive grammars). The bug is fixed in v10.5.3,
which is the version CI builds and tests against.

Install GraphBLAS v10.5.3, then build and test (as in CI):

```bash
git clone https://github.com/DrTimothyAldenDavis/GraphBLAS.git
cd GraphBLAS
git checkout tags/v10.5.3
make compact
sudo make install
cd ..

make                # build LAGraph
make test           # run the full test suite
```

Run the FLPQ tests individually (registered with ctest as `LAGraphX_*`):

```bash
cd build && ctest -R CFL                 # CFPQ tests
cd build && ctest -R RegularPathQuery    # RPQ test
```

Individual test binaries live in `build/experimental/test/`, e.g.
`./build/experimental/test/test_CFL_reachability`.

To use the algorithms, link against `LAGraphX` and call the entry points
declared in `include/LAGraphX.h` (section "Algorithms for working with CFGs
and graphs").

## How it works

All CFPQ algorithms solve the same problem: given a graph whose edges are
labeled with terminal symbols and a context-free grammar (CFG), compute the
vertex pairs (u, v) connected by a path whose edge labels form a word of the
language. The canonical example is the balanced-word grammar
`S -> aSb | ab` (language `{ a^n b^n : n >= 1 }`) over a small labeled
graph: the reachable pairs are exactly those joined by a path spelling a
balanced word.

They share a matrix-based formulation: the grammar is normalized (WCNF,
extended WCNF, or an equivalent recursive state machine), the graph is given
as sparse adjacency matrices — one per terminal symbol (WCNF, RSM, and
Kronecker families) or one per grammar symbol with terminals and
nonterminals sharing a single numbering (EWCNF family) — and the query is
solved with sparse linear-algebra operations executed by
SuiteSparse:GraphBLAS.

The algorithms split into four families by grammar input shape:

| Family | Grammar input | Algorithms |
|---|---|---|
| WCNF | classic WCNF rules | `reachability`, `AllPaths`, `single_path`, `extract_single_path` |
| EWCNF ("adv") | extended WCNF rules + optimization bitmask | `reachability_advanced`, `AllPaths_advanced`, `reachability_multsrc_advanced` |
| RSM | recursive state machine | `reachability_RSM`, `reachability_RSM_blocked` |
| Kronecker | RSM, all-pairs | `AllPaths_Kronecker`, `AllPaths_Kronecker_incr` |

(`reachability_multsrc` is the WCNF multi-source counterpart of
`reachability`.)

The families differ in how the closure is computed: the WCNF and EWCNF
families compute the all-pairs language closure as a fixed point of sparse
matrix multiplications over the Boolean semiring, one matrix per
nonterminal; the RSM family computes multi-source reachability by frontier
traversal over the product of the RSM and the graph; the Kronecker family
builds the Kronecker product of the RSM and the graph and runs a frontier
BFS (or, in the `_incr` variant, an incremental closure update) over it.

WCNF encodes classic Weak Chomsky Normal Form (`N -> AB`, `N -> a`,
`N -> eps`) with terminals and nonterminals numbered in separate ranges.
EWCNF is strictly more expressive: RHS symbols may be terminals or
nonterminals under one shared numbering, unary rules `N -> X` are allowed,
and indexed rule families (`N_i -> A_i B`) are supported. The "adv" family
takes a `uint8_t` optimization bitmask of `LAGRAPH_CFL_OPT_*` flags
(`EMPTY = 1` skip operations on empty matrices, `FORMAT = 2` manage storage
formats, `LAZY = 4` lazy matrix updates, `BLOCK = 8` block optimization for
indexed symbols; `0` disables all).

All entry points validate their inputs through shared strong validators and
follow a uniform output contract: the caller allocates the output handle
array, the function allocates the matrices/vectors and fills the array, and
the caller frees everything after use (`_free_outputs` helpers are provided
where custom element types are involved). Every entry point returns
`GrB_Info` and takes a `char *msg` buffer of at least `LAGRAPH_MSG_LEN`
bytes for human-readable error reporting.

## Benchmarks

Benchmarking will use [CFG_bench](https://github.com/homka122/CFG_bench)
with the [FLPQ_Data](https://github.com/FormalLanguageConstrainedPathQuerying/FLPQ_Data)
dataset. No benchmark results have been produced yet.

### Test environment

<PLACEHOLDER: hardware/software table.>

### Dataset

<PLACEHOLDER: datasets used.>

### Methodology

<PLACEHOLDER: how the benchmarks were run.>

### Results

<PLACEHOLDER: results tables/figures.>

### Reproducing

<PLACEHOLDER: commands to reproduce the results.>

## Visualization

<PLACEHOLDER: benchmark figures.>

---

[![Build Status](https://github.com/GraphBLAS/LAGraph/workflows/LAGraph%20CI%20with%20Builtin%20GraphBLAS/badge.svg)](https://github.com/GraphBLAS/LAGraph/actions)
[![Documentation Status](https://readthedocs.org/projects/lagraph/badge/?version=latest)](https://lagraph.readthedocs.io/en/latest/?badge=latest)

# LAGraph

LAGraph is a library plus a test harness for collecting algorithms that
use GraphBLAS.

See <https://github.com/GraphBLAS/LAGraph> for the source code for LAGraph,
Documentation is at <https://lagraph.readthedocs.org>, and also as a PDF
file in the [LAGraph User Guide (PDF)](./lagraph-readthedocs-io-en-latest.pdf).
Test coverage results are at <https://graphblas.org/LAGraph>.

Currently, SuiteSparse:GraphBLAS v9.0.0 or later is required.  However, use the
latest stable release of SuiteSparse:GraphBLAS for best results.
See <https://github.com/DrTimothyAldenDavis/GraphBLAS>

A simple Makefile is provided but its use is optional. It simplifies the
use of cmake, which is the primary build system for LAGraph.  For Windows,
import the CMakeLists.txt into MS Visual Studio instead.

To compile, run the tests, and install (Linux, Mac):
```
        make
        make test
        sudo make install
```

To compile/install for elsewhere (for example, in /home/me/mystuff/lib
and /home/me/mystuff/include), do not use this Makefile.  Instead, do:
```
        cd build
        cmake -DCMAKE_INSTALL_PREFIX="/home/me/mystuff" ..
        make
        make install
```

To clean up the files:
```
        make clean
```

To uninstall:
```
        make uninstall
```

To compile and run test coverage: use "make cov".  Next, open your browser to
your local file, LAGraph/build/test_coverage/index.html.  Be sure to do "make
clean" afterwards, and then "make" to compile without test coverage.

The test coverage of the latest [CI build](https://github.com/GraphBLAS/LAGraph/actions) is deployed to <https://graphblas.github.io/LAGraph/>.

To run the GAP benchmarks, see the instructions in this file:
```
./src/benchmark/README.md
```

# LAGraph contents

LAGraph contains the following files and folders:

    CMakeLists.txt: a CMake script for compiling/installing/testing LAGraph.

    cmake_modules:  helper scripts for CMake to find GraphBLAS and to provide
        test coverage

    data: small test matrices for the continuous integration tests

    deps: 3rd party dependencies

    doc: documentation

    include: contains the LAGraph.h and LAGraphX.h files
        Do not edit include/LAGraph.h, since it is constructed
        from Config/LAGraph.h.in.

    LICENSE: BSD 2-clause license

    README.md: this file

    src: stable source code for the LAGraph library (LAGraph.h)

        * algorithms: graph algorithms such as BFS, connected components,
            centrality, etc

        * utilities: read/write a graph from a file, etc

    experimental*: draft code under development: (LAGraphX.h)
        do not benchmark without asking the LAGraph authors first

        * algorithms: draft graph algorithms such as Maximal Independent Set

        * utilities: draft utilities

    build: initially empty

    Acknowledgments.txt

    ChangeLog: changes since LAGraph v1.0

    config: LAGraph.h.in, for constructing include/LAGraph.h

    CONTRIBUTING.md: how to contributed to LAGraph

    CODE_OF_CONDUCT.md: code of conduct from
        https://www.contributor-covenant.org/version/2/1/code_of_conduct.html

    Contributors.txt: list of contributors

    Dockerfile

    Makefile: simple scripts that rely on cmake

    papers: papers on LAGraph

    rtdocs: source for the LAGraph documentation

# LAGraph and GraphBLAS

To link against GraphBLAS, first install whatever GraphBLAS library you wish to
use.  LAGraph will use -lgraphblas and will include the GraphBLAS.h file
from its installed location.  Alternatively, the CMakeLists.txt script can use
a relative directory:

    ../GraphBLAS: any GraphBLAS implementation.

So that LAGraph and GraphBLAS reside in the same parent folder.  The include
file for GraphBLAS will be assumed to appear in ../GraphBLAS/Include, and the
compiled GraphBLAS library is assumed to appear in ../GraphBLAS/build.  The
CMake should find GraphBLAS, but if you use a GraphBLAS library that uses a
different structure, then edit the CMakeLists.txt file to point to right
location.

# Authors

    See the Contributors.txt file
