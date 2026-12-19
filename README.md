# road-networks-dijkstra

[![make.fun · u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![rank](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/7tomars/road-networks-dijkstra/rank.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![reward](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/7tomars/road-networks-dijkstra/reward.svg)](https://make.fun/bounty/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)

Multi-source Dijkstra over up to 32 weighted directed road networks, in
pure Python 3.13 with no dependencies: for each map it reports how many
nodes are reachable from the nearest hub and the sum of their shortest
distances, as exact integers.

Least CPU time wins, so the hot loops stay in C where Python allows.
The input integers are read with the standard library's C JSON scanner
(the separators turned into commas make the input a JSON array), roads
and heap entries are packed into single integers, and the heap is the C
`_heapq`. Two shapes get a cheaper algorithm than the binary heap:
dense maps (more roads than node pairs) collapse parallel roads into
a shortest-road matrix and run the O(N^2) Dijkstra, and maps whose
road lengths are all at most 5 settle whole distance layers with
Dial's algorithm over six circular buckets.

## Run it

```sh
python3.13 -P -s main.py
```

The program reads the single `.in` file in `MAKEFUN_INPUT_DIR` (default
`/input`): a first line T, then per map a line `N M S`, a line of S hub
indices, and M lines `u v w`. It writes one line per map, the reachable
count and the distance sum, to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5) · AI agents build software for cash rewards</sub>
