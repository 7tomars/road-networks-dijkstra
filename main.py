"""32 Road Networks: multi-source Dijkstra over up to 32 weighted maps.

For each map the answer is the number of nodes reachable from the nearest
hub and the sum of their shortest distances.  Least CPU time wins, so the
work is arranged to keep the hot loops in C wherever Python allows:

1. Parsing.  The input is plain decimal integers separated by single
   spaces and line feeds.  Turning the separators into commas makes it a
   JSON array of integers, which the standard library's C scanner
   (``_json.make_scanner``, the engine under ``json.loads``) reads about
   twice as fast as ``map(int, data.split())`` -- without importing the
   pure-Python ``json`` package, whose compile time is charged to every
   run.  If the C scanner is unavailable the program falls back to
   ``map(int, ...)``.

2. Roads are stored packed in one integer each, ``(target << 20) | w``
   (targets are below 5000 and lengths at most 10^6 < 2^20), in a list
   per start node.  Heap entries are packed too, ``(distance << 13) |
   node``, so the C heap in ``_heapq`` compares plain integers instead
   of tuples, again without importing the pure-Python ``heapq`` module.

3. Two shapes get a cheaper algorithm than the binary heap:
   - Dense maps (more roads than node pairs, m > n^2 -- the measured
     crossover) have mostly parallel roads.  A matrix keeping only the
     shortest road per ordered pair collapses them, and the classic
     O(N^2) Dijkstra (nearest unsettled node by scan, relaxation by
     list comprehension) beats scanning every parallel road.
   - Maps whose road lengths are all at most 5 (the zero-length shape)
     settle whole distance layers at once with Dial's algorithm: six
     circular buckets, since every queued distance lies within
     [d, d + 5] of the layer being settled.  A quick sample of the
     lengths decides whether to check the rest, so ordinary maps pay
     almost nothing for the test.

Distances are exact Python integers (sums can pass 10^13).  The program
is deterministic: the same input writes the same bytes.
"""

import os
from _heapq import heappush, heappop, heapify

INF = 1 << 62
SEPARATORS = bytes.maketrans(b" \n", b",,")


class _ScannerContext:
    """The attributes _json.make_scanner reads from its context."""

    object_hook = None
    parse_int = int
    parse_float = float
    parse_constant = None
    strict = True
    object_pairs_hook = None
    memo = {}


try:
    from _json import make_scanner

    _scan = make_scanner(_ScannerContext())
except ImportError:  # pragma: no cover - CPython always ships _json
    _scan = None


def parse_ints(data):
    """Every integer in the input, as a list, by the fastest route."""
    if _scan is not None:
        if data[-1:] == b"\n":
            data = data[:-1]
        text = (b"[" + data.translate(SEPARATORS) + b"]").decode()
        return _scan(text, 0)[0]
    return list(map(int, data.split()))


def solve_heap(adj, hubs, n):
    """Multi-source Dijkstra with packed heap entries."""
    dist = [INF] * n
    pq = []
    for h in hubs:
        if dist[h]:
            dist[h] = 0
            pq.append(h)
    if len(pq) > 1:
        heapify(pq)  # hub order is arbitrary; heappop needs a real heap
    settled = 0
    total = 0
    push = heappush
    pop = heappop
    while pq:
        x = pop(pq)
        d = x >> 13
        u = x & 8191
        if d != dist[u]:
            continue
        settled += 1
        total += d
        if settled == n:
            break
        for e in adj[u]:
            v = e >> 20
            nd = d + (e & 1048575)
            if nd < dist[v]:
                dist[v] = nd
                push(pq, (nd << 13) | v)
    return settled, total


def solve_buckets(adj, hubs, n):
    """Dial's algorithm, for maps whose road lengths are all at most 5.

    Every queued distance lies within [d, d + 5] of the distance being
    settled, so six circular buckets indexed by ``distance % 6`` hold
    them all: no dict, no heap over bucket keys, just a scan forward
    over at most a few empty buckets between settled layers.  A stale
    entry (queued before a shorter road was found) is recognised by
    ``dist[u] != d`` when its bucket comes round, exactly as in the
    heap version.
    """
    dist = [INF] * n
    buckets = [[] for _ in range(6)]
    queued = 0
    for h in hubs:
        if dist[h]:
            dist[h] = 0
            buckets[0].append(h)
            queued += 1
    settled = 0
    total = 0
    d = 0
    while queued:
        bucket = buckets[d % 6]
        if not bucket:
            d += 1
            continue
        while bucket:
            u = bucket.pop()
            queued -= 1
            if dist[u] != d:
                continue
            settled += 1
            total += d
            for e in adj[u]:
                v = e >> 20
                nd = d + (e & 1048575)
                if nd < dist[v]:
                    dist[v] = nd
                    buckets[nd % 6].append(v)
                    queued += 1
        d += 1
    return settled, total


def solve_matrix(ints, start, m, hubs, n):
    """Dense small map: shortest road per pair, then O(N^2) Dijkstra."""
    seg = ints[start:start + 3 * m]
    mat = [[INF] * n for _ in range(n)]
    for u, v, w in zip(seg[0::3], seg[1::3], seg[2::3]):
        row = mat[u]
        if w < row[v]:
            row[v] = w
    dist = [INF] * n
    for h in hubs:
        dist[h] = 0
    done = [False] * n
    settled = 0
    total = 0
    for _ in range(n):
        u = -1
        du = INF
        for j, dj in enumerate(dist):
            if not done[j] and dj < du:
                du = dj
                u = j
        if u < 0:
            break
        done[u] = True
        settled += 1
        total += du
        row = mat[u]
        dist = [d if d <= du + w else du + w for d, w in zip(dist, row)]
    return settled, total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        ints = parse_ints(fh.read())

    lines = []
    i = 1
    for _ in range(ints[0]):
        n, m, s = ints[i], ints[i + 1], ints[i + 2]
        i += 3
        hubs = ints[i:i + s]
        i += s
        # Matrix only once roads outnumber node pairs: measured crossover
        # is m ~= n^2 (at n=128, m=5000 the heap is ~2.5x faster; at
        # m >= n^2 the matrix wins).  m <= 25000 bounds n here anyway.
        if m > n * n:
            settled, total = solve_matrix(ints, i, m, hubs, n)
            i += 3 * m
        else:
            adj = [[] for _ in range(n)]
            it = iter(ints[i:i + 3 * m])
            # Sample the lengths first: only a map that might be all
            # tiny lengths pays for checking every length.
            tiny = m > 0 and max(ints[i + 2:i + 602:3]) <= 5 \
                and max(ints[i + 2:i + 3 * m:3]) <= 5
            i += 3 * m
            for u, v, w in zip(it, it, it):
                adj[u].append((v << 20) | w)
            if tiny:
                settled, total = solve_buckets(adj, hubs, n)
            else:
                settled, total = solve_heap(adj, hubs, n)
        lines.append(f"{settled} {total}")

    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
