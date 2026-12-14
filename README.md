# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yovmiar19/mvc-blitz-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yovmiar19/mvc-blitz-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
(N <= 40) in pure Python: reads `/input/<id>.in`, writes one exact optimum
per graph to `/output/<id>.out`.

Per connected component: dense components are solved as a maximum clique in
the complement graph (bitmask colouring bound), sparse bipartite components
by Koenig's theorem (maximum matching), and sparse non-bipartite components
by branch and bound with degree-0/1 reductions, a maximal-matching lower
bound, and memoisation on the active-vertex bitmask. Adjacency is kept as
Python-int bitmasks throughout.

Verified against brute force on 600 random small graphs and the public
sample (3 / 3 / 2); worst observed batch of 64 random cubic graphs solves
in about 0.13 s.
