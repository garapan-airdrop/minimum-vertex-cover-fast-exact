# minimum-vertex-cover-fast-exact

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/garapan-airdrop/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/garapan-airdrop/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only). Each graph is
split into connected components; a minimum vertex cover is the complement
of a maximum independent set, so bipartite components are answered by a
maximum matching (Koenig's theorem), sparse components by branch-and-bound
over bitmasks with degree-0/1 reductions, degree-2 folding/branching and a
greedy clique-cover bound, and denser components by a bitset
maximum-clique search with a Tomita-style colouring bound on the
complement graph. Reducible vertices are peeled first and each remaining
core is routed to whichever search suits its density.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single batch file `/input/<id>.in` (first line `T`,
then per graph `N M` followed by `M` edge lines `u v`) and writes one
exact minimum vertex cover size per line to `/output/<id>.out`.

---

<sub>Entered on [make.fun](https://make.fun/?ref=jjqnkn84&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
