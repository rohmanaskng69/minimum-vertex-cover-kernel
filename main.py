#!/usr/bin/env python3
"""Exact minimum vertex cover sizes for a batch of small undirected graphs.

Reads the batch from the single file in /input/ and writes one integer per
graph to the matching file in /output/.  A minimum vertex cover is the
complement of a maximum independent set, so the solver computes the
independence number alpha and answers N - alpha.

Two exact bitmask engines share the work, chosen by average degree:
  * sparse graphs: branch on a maximum-degree vertex (drop it, or take it
    into the independent set), with degree<=1 vertices taken immediately;
  * denser graphs: BBMC-style maximum-clique search on the complement
    graph, pruned by a greedy colouring bound, after the same degree<=1
    kernel reduction.
Sparse-ish graphs are first split into connected components and each
component is routed separately.  Adjacency is one Python int bitmask per
vertex, so duplicate or reversed edge lines collapse for free.
"""
from os import chmod, listdir

BITS = [1 << i for i in range(64)]


def solve(n, adj):
    """Exact minimum vertex cover size of one graph (adj = bitmasks)."""
    if n == 0:
        return 0
    degs = [a.bit_count() for a in adj]
    dsum = sum(degs)

    def alpha_mis(p0):
        # Greedy independent set (degree ascending) seeds the lower bound.
        verts = []
        r = p0
        while r:
            b = r & -r
            verts.append(b.bit_length() - 1)
            r ^= b
        verts.sort(key=lambda v: degs[v])
        best = 0
        blocked = 0
        for v in verts:
            if not blocked >> v & 1:
                best += 1
                blocked |= adj[v] | BITS[v]

        def rec(p, cur):
            nonlocal best
            while p:
                if cur + p.bit_count() <= best:
                    return
                leaf = -1
                lnb = 0
                maxv = -1
                maxd = -1
                r = p
                while r:
                    b = r & -r
                    v = b.bit_length() - 1
                    r ^= b
                    nb = adj[v] & p
                    d = nb.bit_count()
                    if d <= 1:
                        leaf = v
                        lnb = nb
                        break
                    if d > maxd:
                        maxd = d
                        maxv = v
                if leaf >= 0:
                    # A leaf (or isolated vertex) is in some maximum
                    # independent set: take it, drop its neighbour.
                    cur += 1
                    p &= ~(BITS[leaf] | lnb)
                    continue
                rec(p & ~BITS[maxv], cur)
                rec(p & ~(BITS[maxv] | adj[maxv]), cur + 1)
                return
            if cur > best:
                best = cur

        rec(p0, 0)
        return best

    def alpha_bbmc(p0):
        base = 0
        p = p0
        # Kernel reduction: repeatedly take degree<=1 vertices.
        while True:
            found = -1
            fnb = 0
            r = p
            while r:
                b = r & -r
                v = b.bit_length() - 1
                r ^= b
                nb = adj[v] & p
                if nb.bit_count() <= 1:
                    found = v
                    fnb = nb
                    break
            if found < 0:
                break
            base += 1
            p &= ~(BITS[found] | fnb)
        if not p:
            return base
        # Complement adjacency: an independent set here is a clique there.
        comp = [~adj[v] & ~BITS[v] for v in range(n)]
        verts = []
        r = p
        while r:
            b = r & -r
            verts.append(b.bit_length() - 1)
            r ^= b
        verts.sort(key=lambda v: degs[v])
        best = 0
        blocked = 0
        for v in verts:
            if not blocked >> v & 1:
                best += 1
                blocked |= adj[v] | BITS[v]

        def expand(depth, p):
            nonlocal best
            # Greedy colouring of the complement graph bounds any clique
            # inside p by the largest colour used.
            vs = []
            cs = []
            uncolored = p
            color = 0
            while uncolored:
                color += 1
                avail = uncolored
                while avail:
                    b = avail & -avail
                    v = b.bit_length() - 1
                    vs.append(v)
                    cs.append(color)
                    uncolored ^= b
                    avail &= ~b
                    avail &= ~comp[v]
            for i in range(len(vs) - 1, -1, -1):
                if depth + cs[i] <= best:
                    return
                v = vs[i]
                newp = p & comp[v]
                if newp:
                    expand(depth + 1, newp)
                elif depth + 1 > best:
                    best = depth + 1
                p &= ~BITS[v]

        expand(0, p)
        return base + best

    full = (1 << n) - 1
    if dsum <= 3.5 * n:
        return n - alpha_mis(full)
    if dsum > 6 * n:
        return n - alpha_bbmc(full)
    # In between: split into components and route each one separately.
    alpha = 0
    rem = full
    while rem:
        seed = rem & -rem
        cmask = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                nxt |= adj[v]
            frontier = nxt & rem & ~cmask
            cmask |= frontier
        rem &= ~cmask
        cn = cmask.bit_count()
        if cn == 1:
            alpha += 1
            continue
        cdsum = 0
        r = cmask
        while r:
            b = r & -r
            cdsum += degs[b.bit_length() - 1]
            r ^= b
        if cdsum <= 3.5 * cn:
            alpha += alpha_mis(cmask)
        else:
            alpha += alpha_bbmc(cmask)
    return n - alpha


def run(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    t = ints[0]
    i = 1
    out = []
    bits = BITS
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = ints[i]
            v = ints[i + 1]
            i += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        out.append(str(solve(n, adj)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        for cand in names:
            if cand.endswith(".in"):
                name = cand
                break
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        stem = name[:-3] if name.endswith(".in") else name
        out_path = "/output/" + stem + ".out"
        with open(out_path, "w") as fh:
            fh.write(run(data))
        chmod(out_path, 0o644)
    else:
        # Local fallback only; grading always provides /input.
        import sys
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
