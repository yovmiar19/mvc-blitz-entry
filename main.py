"""Exact minimum vertex cover batch solver.

Reads a batch of up to 64 undirected graphs (N <= 40) from /input/<id>.in
and writes the exact minimum vertex cover size of each to /output/<id>.out.

Per connected component the solver dispatches:
  * bipartite components -> Koenig: size of a maximum matching;
  * sparse components    -> branch and bound on vertices (degree-0/1
    reductions, maximal-matching lower bound, memoised on the active
    vertex bitmask);
  * dense components     -> maximum independent set as a maximum clique
    in the complement graph (Tomita-style colouring bound), answer
    n - alpha.
Adjacency is kept as Python-int bitmasks throughout.
"""

import os
import sys

sys.setrecursionlimit(10000)


def matching_lb(adj, mask):
    """Size of a greedy maximal matching inside mask (lower bound)."""
    cnt = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        nb = adj[v] & m
        if nb:
            m ^= nb & -nb
            cnt += 1
    return cnt


def vc_branch(adj, mask):
    """Exact minimum vertex cover of the subgraph induced by mask."""
    memo = {}

    def f(mask, bound):
        # Returns min(exact cover size, bound); a return below bound is
        # exact and memoised, a return equal to bound means "no cover
        # smaller than bound" and is not memoised.
        got = memo.get(mask)
        if got is not None:
            return got if got < bound else bound
        orig = mask
        add = 0
        # Degree-0 / degree-1 reductions: an isolated vertex is free; for
        # a leaf, some optimum takes its neighbour.
        while mask:
            reduced = False
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                if not nb:
                    mask ^= lsb
                    reduced = True
                elif nb & (nb - 1) == 0:
                    add += 1
                    mask &= ~(lsb | nb)
                    reduced = True
                    break
            if not reduced:
                break
        if add >= bound:
            return bound
        if not mask:
            memo[orig] = add
            return add
        lb = matching_lb(adj, mask)
        if add + lb >= bound:
            return bound
        # Endpoints of a maximal matching form a cover: an upper bound.
        best = 2 * lb
        if best > bound - add:
            best = bound - add
        if lb < best:
            # Branch on a maximum-degree vertex v: take v, or take all
            # of its neighbours.
            bv = -1
            bd = -1
            bnb = 0
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                if d > bd:
                    bd = d
                    bv = v
                    bnb = nb
            rest = mask ^ (1 << bv)
            val = 1 + f(rest, best - 1)
            if val < best:
                best = val
            if bd < best:
                val = bd + f(rest & ~bnb, best - bd)
                if val < best:
                    best = val
        ans = add + best
        if ans < bound:
            memo[orig] = ans
        return ans

    # A tight root bound helps on near-regular sparse graphs (cubic-like,
    # where the matching bound is weak); elsewhere exact memoisation of
    # subproblems wins, so search with no bound.
    degs = []
    m = mask
    while m:
        lsb = m & -m
        degs.append((adj[lsb.bit_length() - 1] & mask).bit_count())
        m ^= lsb
    if not degs or min(degs) < 2 or max(degs) > 4 or \
            10 * sum(degs) < 28 * len(degs):
        return f(mask, 999)
    # Greedy maximum-degree cover at the root gives the initial bound.
    gm = mask
    greedy = 0
    while gm:
        bv = -1
        bd = 0
        m = gm
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & gm).bit_count()
            if d > bd:
                bd = d
                bv = v
        if not bd:
            break
        greedy += 1
        gm &= ~(1 << bv)
    return f(mask, greedy + 1)


def max_clique(cadj, n):
    """Tomita-style maximum clique with bitmask greedy colouring bound;
    cadj = complement adjacency masks over local indices 0..n-1
    (ordered by decreasing complement degree). Returns clique size."""
    full = (1 << n) - 1
    # Greedy clique in index order for an initial lower bound.
    best = 0
    cand = full
    v = 0
    while cand:
        if cand >> v & 1:
            best += 1
            cand &= cadj[v]
        v += 1

    def expand(mask, depth):
        nonlocal best
        # Greedy colouring of mask: colour classes are independent sets
        # in the complement graph, built with bit operations only.
        verts = []
        colors = []
        uncolored = mask
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                uncolored ^= lsb
                avail &= ~cadj[v] & ~lsb
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_mask = mask & cadj[v]
            if new_mask:
                expand(new_mask, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            mask &= ~(1 << v)

    expand(full, 0)
    return best


def bipartite_cover(adj, verts, color):
    """Maximum matching (Kuhn) on a bipartite component; by Koenig its
    size is the minimum vertex cover size."""
    match_r = {}

    def augment(v, seen):
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    total = 0
    for v in verts:
        if color[v] == 0 and augment(v, set()):
            total += 1
    return total


def component_cover(adj, verts):
    n = len(verts)
    if n == 1:
        return 0
    mask = 0
    degsum = 0
    for v in verts:
        mask |= 1 << v
        degsum += adj[v].bit_count()
    if 2 * degsum > 9 * n:
        # Dense: maximum independent set = maximum clique of complement.
        # Local indices ordered by decreasing complement degree.
        verts = sorted(verts, key=lambda v: adj[v].bit_count())
        index = {v: i for i, v in enumerate(verts)}
        cadj = [0] * n
        for v in verts:
            cm = 0
            nb = mask & ~adj[v] & ~(1 << v)
            while nb:
                lsb = nb & -nb
                cm |= 1 << index[lsb.bit_length() - 1]
                nb ^= lsb
            cadj[index[v]] = cm
        return n - max_clique(cadj, n)
    # Bipartite test by BFS colouring.
    color = {verts[0]: 0}
    stack = [verts[0]]
    bipartite = True
    while stack and bipartite:
        v = stack.pop()
        cv = color[v] ^ 1
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            cu = color.get(u)
            if cu is None:
                color[u] = cv
                stack.append(u)
            elif cu != cv:
                bipartite = False
                break
    if bipartite:
        return bipartite_cover(adj, verts, color)
    return vc_branch(adj, mask)


def solve_graph(n, adj):
    seen = [False] * n
    total = 0
    for s in range(n):
        if seen[s] or not adj[s]:
            seen[s] = True
            continue
        verts = []
        stack = [s]
        seen[s] = True
        while stack:
            v = stack.pop()
            verts.append(v)
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                if not seen[u]:
                    seen[u] = True
                    stack.append(u)
        total += component_cover(adj, verts)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    out = "/output/" + (name[:-3] + ".out" if name.endswith(".in")
                         else name + ".out")
    os.makedirs("/output", exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
