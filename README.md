# vertex-cover-kernel-054d19

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-kernel-054d19/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-kernel-054d19/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs up to 40 vertices,
entered on [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
leaf peeling, bitmask-frontier component splitting, Koenig matching
for bipartite components, direct answers for cliques and cycles, and
a bit-parallel branch-and-bound maximum clique on the complement for
general components. Python standard library only.

## Run it

```sh
python3 main.py < sample.txt
```

In grading it reads the single `/input/<id>.in` batch (honouring
`$MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (honouring
`$MAKEFUN_OUTPUT_DIR`), one minimum-cover size per line.
