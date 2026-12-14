"""Exact minimum vertex cover for batches of small undirected graphs.

Reads the single batch file in /input and writes one answer per graph to
/output.  A minimum vertex cover is the complement of a maximum independent
set, so each connected component is solved as a maximum independent set
problem over Python-int bitmasks:

* bipartite components are answered by a maximum matching (Koenig);
* sparse components use branch-and-bound with degree-0/1 reductions,
  degree-2 folding/branching and a greedy clique-cover bound;
* denser components use a bitset maximum-clique search (Tomita-style
  colouring bound) on the complement graph.
"""

import os

BITS = tuple(1 << i for i in range(64))


def greedy_independent(adj, mask):
    """Greedy independent set taking low-degree vertices first."""
    verts = []
    degs = [0] * 64
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        verts.append(v)
        degs[v] = (adj[v] & mask).bit_count()
        m ^= lsb
    verts.sort(key=degs.__getitem__)
    blocked = 0
    taken = 0
    for v in verts:
        bit = BITS[v]
        if not blocked & bit:
            taken += 1
            blocked |= bit | adj[v]
    return taken


def branch_search(adj0, mask):
    """Maximum independent set size by branch-and-bound (sparse graphs)."""
    best = greedy_independent(adj0, mask)
    bit_count = int.bit_count

    def search(adj, mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            # One scan: collect reducible vertices, degree extremes.
            m = mask
            lows = 0
            maxdeg = -1
            maxv = -1
            mindeg = 99
            minv = -1
            cnt = 0
            degsum = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                cnt += 1
                d = bit_count(adj[v] & mask)
                degsum += d
                if d <= 1:
                    lows |= lsb
                if d > maxdeg:
                    maxdeg = d
                    maxv = v
                if d < mindeg:
                    mindeg = d
                    minv = v
            if lows:
                # A vertex of degree <= 1 belongs to some optimum.
                while lows:
                    lsb = lows & -lows
                    v = lsb.bit_length() - 1
                    lows ^= lsb
                    if mask & lsb and bit_count(adj[v] & mask) <= 1:
                        cur += 1
                        mask &= ~(lsb | adj[v])
                continue
            if mindeg == 2:
                v = minv
                nb = adj[v] & mask
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ BITS[a]).bit_length() - 1
                if (adj[a] >> b) & 1:
                    # Triangle corner: take v itself.
                    cur += 1
                    mask &= ~(BITS[v] | adj[v])
                    continue
                if degsum <= 3.2 * cnt:
                    # Fold the two neighbours into one vertex; the
                    # optimum grows by exactly one over the folded graph.
                    merged = (adj[a] | adj[b]) & mask
                    merged &= ~(BITS[v] | BITS[a] | BITS[b])
                    nadj = adj[:]
                    nadj[a] = merged
                    mm = merged
                    while mm:
                        lsb = mm & -mm
                        w = lsb.bit_length() - 1
                        mm ^= lsb
                        nadj[w] = (adj[w] | BITS[a]) & ~(BITS[b] | BITS[v])
                    search(nadj, mask & ~(BITS[v] | BITS[b]), cur + 1)
                    return
            break
        if cur + cnt <= best:
            return
        if degsum >= 3.5 * cnt:
            # Greedy clique cover bounds the independent set size.
            limit = best - cur
            bound = 0
            rem = mask
            while rem:
                bound += 1
                if bound > limit:
                    break
                cand = rem
                while cand:
                    lsb = cand & -cand
                    v = lsb.bit_length() - 1
                    rem ^= lsb
                    cand &= adj[v]
            else:
                return
        if mindeg == 2:
            # Either v is taken, or both of its neighbours are.
            v = minv
            nb = adj[v] & mask
            a = (nb & -nb).bit_length() - 1
            b = (nb ^ BITS[a]).bit_length() - 1
            search(adj, mask & ~(BITS[a] | adj[a] | BITS[b] | adj[b]), cur + 2)
            search(adj, mask & ~(BITS[v] | adj[v]), cur + 1)
            return
        v = maxv
        bit = BITS[v]
        if maxdeg * 3 > cnt:
            search(adj, mask ^ bit, cur)
            search(adj, mask & ~(bit | adj[v]), cur + 1)
        else:
            search(adj, mask & ~(bit | adj[v]), cur + 1)
            search(adj, mask ^ bit, cur)

    search(adj0, mask, 0)
    return best


def clique_search(adj, mask, n):
    """Maximum independent set size as a maximum clique in the complement."""
    cadj = [0] * n
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cadj[v] = mask ^ adj[v] ^ lsb
    best = greedy_independent(adj, mask)

    def expand(rsize, cand):
        nonlocal best
        # Greedy colouring of the complement graph: colour classes are
        # cliques of the original graph, so colours bound any clique.
        ordered = []
        colors = []
        oapp = ordered.append
        capp = colors.append
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oapp(v)
                capp(color)
                uncolored ^= lsb
                # Same colour class = clique in the original graph:
                # only original neighbours of v can still join it.
                avail &= adj[v]
        for i in range(len(ordered) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = ordered[i]
            bit = BITS[v]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(rsize + 1, new_cand)
            elif rsize + 1 > best:
                best = rsize + 1
            cand ^= bit

    expand(0, mask)
    return best


def matching_size(adj, black, white):
    """Maximum bipartite matching (greedy seed, then augmenting paths)."""
    if black.bit_count() > white.bit_count():
        black, white = white, black
    left = []
    m = black
    while m:
        lsb = m & -m
        left.append(lsb.bit_length() - 1)
        m ^= lsb
    match_r = {}
    matched_l = set()
    for u in left:
        nb = adj[u] & white
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w not in match_r:
                match_r[w] = u
                matched_l.add(u)
                break

    def augment(u, seen):
        nb = adj[u] & white
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in left:
        if u not in matched_l:
            augment(u, set())
    return len(match_r)


def reduce_mask(adj, mask):
    """Strip degree-<=1 vertices (and triangle corners) into the set."""
    cur = 0
    bit_count = int.bit_count
    while mask:
        m = mask
        lows = 0
        mindeg = 99
        minv = -1
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = bit_count(adj[v] & mask)
            if d <= 1:
                lows |= lsb
            if d < mindeg:
                mindeg = d
                minv = v
        if lows:
            while lows:
                lsb = lows & -lows
                v = lsb.bit_length() - 1
                lows ^= lsb
                if mask & lsb and bit_count(adj[v] & mask) <= 1:
                    cur += 1
                    mask &= ~(lsb | adj[v])
            continue
        if mindeg == 2:
            v = minv
            nb = adj[v] & mask
            a = (nb & -nb).bit_length() - 1
            b = (nb ^ BITS[a]).bit_length() - 1
            if (adj[a] >> b) & 1:
                cur += 1
                mask &= ~(BITS[v] | adj[v])
                continue
        break
    return cur, mask


def component_cover(adj, comp, black, white, bip, degsum, mindeg, n):
    """Minimum vertex cover size of one connected component."""
    if bip:
        return matching_size(adj, black, white)
    cnt = comp.bit_count()
    if mindeg > 2:
        if degsum <= 3.6 * cnt:
            return cnt - branch_search(adj, comp)
        return cnt - clique_search(adj, comp, n)
    # Peel reducible vertices first, then solve each remaining core with
    # whichever search suits its density.
    mis, rest = reduce_mask(adj, comp)
    while rest:
        seed = rest & -rest
        core = 0
        frontier = seed
        seen = seed
        while frontier:
            core |= frontier
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nxt |= adj[v]
            frontier = nxt & rest & ~seen
            seen |= frontier
        ds = 0
        mn = 99
        m = core
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & core).bit_count()
            ds += d
            if d < mn:
                mn = d
        cc = core.bit_count()
        if ds <= 3.6 * cc or (mn <= 2 and ds <= 5 * cc):
            mis += branch_search(adj, core)
        else:
            mis += clique_search(adj, core, n)
        rest &= ~core
    return cnt - mis


def solve_graph(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BITS[v]
    total = 0
    while active:
        seed = active & -active
        comp = 0
        frontier = seed
        seen = seed
        black = 0
        white = 0
        bip = True
        level = 0
        degsum = 0
        mindeg = 99
        while frontier:
            if level & 1:
                white |= frontier
            else:
                black |= frontier
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nb = adj[v] & active
                d = nb.bit_count()
                degsum += d
                if d < mindeg:
                    mindeg = d
                if nb & frontier:
                    bip = False
                nxt |= nb
            frontier = nxt & ~seen
            seen |= frontier
            level += 1
        total += component_cover(adj, comp, black, white, bip, degsum, mindeg, n)
        active &= ~comp
    return total


def main():
    name = None
    for entry in os.listdir("/input"):
        if entry.endswith(".in"):
            name = entry
            break
    with open("/input/" + name, "rb") as fh:
        data = list(map(int, fh.read().split()))
    bits = BITS
    answers = []
    i = 1
    for _ in range(data[0]):
        n = data[i]
        m = data[i + 1]
        i += 2
        adj = [0] * n
        ends_a = data[i:i + 2 * m:2]
        ends_b = data[i + 1:i + 2 * m:2]
        i += 2 * m
        for u, v in zip(ends_a, ends_b):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(solve_graph(adj, n)))
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
