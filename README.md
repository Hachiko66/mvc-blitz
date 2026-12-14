[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hachiko66/mvc-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hachiko66/mvc-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover — fast exact solver

Reads a batch of undirected graphs (up to 64 graphs, up to 40 vertices
each) from the only file in `/input/*.in` and writes the exact minimum
vertex cover size of each graph, one integer per line, to
`/output/<same-id>.out`. With no `/input` file it falls back to
stdin/stdout for local testing.

## Method

The answer is `N - alpha`, where `alpha` is the maximum independent
set size. Per graph, in pure Python 3.13 (standard library only) with
all graph state in integer bitmasks:

1. **Leaf stripping** — vertices of degree ≤ 1 always belong to some
   maximum independent set; remove them (and their neighbour)
   repeatedly. This alone solves trees, forests and much sparse
   structure.
2. **Component split** — remaining connected components are solved
   separately and summed.
3. **Bipartite shortcut** — a sparse component that turns out to be
   bipartite is answered by König's theorem from a maximum matching
   (Kuhn's algorithm).
4. **Maximum clique on the complement** — otherwise a Tomita-style
   branch and bound: greedy colouring of the complement graph
   partitions the candidate vertices into cliques of the original
   graph, so a vertex's colour number bounds any independent set
   through it and prunes the search. A greedy independent set in
   ascending degree order seeds the lower bound.
5. **Degree-order relabelling** — sparse irregular components are
   relabelled in ascending degree order first, so the colouring scan
   meets the highest complement-degree vertices first and the bound
   gets much tighter (measured ~2× on sparse random graphs).

Duplicate edges (either direction) are absorbed for free by the
bitmask adjacency construction.
