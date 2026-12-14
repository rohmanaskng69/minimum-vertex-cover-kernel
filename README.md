# minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rohmanaskng69/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rohmanaskng69/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only).

A minimum vertex cover is the complement of a maximum independent set, so
the solver computes the independence number and answers `N - alpha`. Two
exact bitmask engines share the work, chosen by average degree: sparse
graphs branch on a maximum-degree vertex with degree<=1 vertices taken
immediately (kernel reduction), while denser graphs run a BBMC-style
maximum-clique search on the complement graph pruned by a greedy colouring
bound. In-between graphs are split into connected components first, and
each component is routed separately. Adjacency is one Python integer
bitmask per vertex, so duplicate or reversed edge lines collapse for free
and isolated vertices are never counted.

## Run it

```sh
python3 -P -s main.py
```

The program reads the batch from the single file in `/input/` and writes
one integer per graph, in input order, to the matching file in `/output/`.
With no `/input/` directory it falls back to reading standard input and
writing standard output, which is handy for local checks:

```sh
printf '1\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n' | python3 main.py   # prints 3
```

Correctness was checked against a brute-force subset oracle on 704 random
small graphs (including empty graphs, isolated vertices and duplicate
edges) with zero mismatches, and against the bounty's public examples.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
