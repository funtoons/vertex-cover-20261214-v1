# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/funtoons/vertex-cover-20261214-v1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/funtoons/vertex-cover-20261214-v1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure Python 3 standard library. Reads the batch from
`/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes one answer per line
to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).

## Method

- Bitmask adjacency; duplicate edges collapse naturally.
- Sparse graphs are checked for bipartiteness first: by Koenig's theorem
  the cover size is then a maximum matching (Kuhn's algorithm).
- Irregular sparse graphs are relabelled by increasing degree, which
  tightens the colouring bound below.
- Each connected component is stripped of leaves/isolated vertices (some
  maximum independent set contains them), then solved as a maximum
  independent set, i.e. a maximum clique in the complement graph, with a
  Tomita-style branch and bound: greedy colouring bound, minimum-degree
  greedy lower bound. The cover size is `N - alpha`.

Verified against brute force on thousands of random small graphs and
against the public examples (answers 3, 3, 2 for the brief's sample).

## Run

```sh
python3 -P -s main.py
```
