# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ryukaa853/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ryukaa853/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs (N <= 40) in pure Python 3.13, standard library only. Least CPU
wins, so the solver is built around Python-int bitmasks.

## Algorithm

- Adjacency is stored as bitmasks, so duplicate or reversed edges
  collapse for free.
- Each graph is split into connected components in one frontier
  expansion that also two-colours the component level by level; an
  edge inside one BFS level is exactly an odd cycle.
- Bipartite components are solved in polynomial time by Koenig's
  theorem (minimum vertex cover = maximum matching, Kuhn augmenting
  paths from the smaller colour class).
- Non-bipartite components use `cover = N - alpha(G)`: sparse ones
  first shed leaves (some optimum independent set contains every
  degree-1 vertex), then a bitset Tomita-style maximum-clique search
  (BBMC) runs on the complement graph, where greedy colouring classes
  are cliques of G — the classic clique-cover bound on alpha. This
  solver was benchmarked against an independent-set branch and bound
  with a clique-cover bound and beat it on random-regular, G(n, p),
  planted-cover and circulant batches; the leaf reduction closes the
  gap on very sparse graphs.

Verified against all three public examples and a 2,500-graph fuzz
against brute force (N <= 16, densities 0–1, duplicate edges and
isolated vertices included), with identical output across repeated
runs.

## Run

The entry reads the single batch file in `/input/<id>.in` and writes
one integer per graph to `/output/<id>.out`:

```sh
python3 -P -s main.py
```

Input format: line 1 is `T`; each graph starts with `N M` followed by
`M` lines `u v`.

<sub>Entered on [make.fun](https://make.fun/?ref=8tc4hwe6&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
