"""Exact minimum vertex cover size for batches of small graphs.

Method: answer = N - alpha, where alpha is the maximum independent set
size.  Alpha is found per connected component (after stripping vertices
of degree <= 1, which always belong to some maximum independent set) by
a Tomita-style maximum-clique branch and bound on the complement graph:
greedy colouring of the complement partitions the remaining vertices
into cliques of the original graph, so the colour number of a vertex
bounds any independent set through it.  Sparse components are first
checked for bipartiteness (then Koenig's theorem gives the answer from
a maximum matching), and sparse irregular components are relabelled in
ascending degree order, which makes the greedy colouring much tighter.
All graph state is held in Python integer bitmasks.
"""

import os
import sys


def component_alpha(adj, comp, cm, verts, n):
    """Maximum independent set size of one connected component.

    adj: adjacency masks of the whole graph (original labels).
    comp: complement adjacency masks (original labels).
    cm: bitmask of the component's vertices; verts: those vertices.
    """
    k = len(verts)
    degs = [(adj[v] & cm).bit_count() for v in verts]
    edges = sum(degs) // 2

    # Sparse component: if it is bipartite, alpha = k - (max matching).
    if edges <= 3 * k:
        color = [-1] * n
        color[verts[0]] = 0
        stack = [verts[0]]
        bipartite = True
        while stack and bipartite:
            v = stack.pop()
            nb = adj[v] & cm
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if color[u] < 0:
                    color[u] = color[v] ^ 1
                    stack.append(u)
                elif color[u] == color[v]:
                    bipartite = False
                    break
        if bipartite:
            match_r = {}
            seen = [0] * n
            stamp = [0]

            def try_kuhn(u):
                nb = adj[u] & cm
                while nb:
                    b = nb & -nb
                    w = b.bit_length() - 1
                    nb ^= b
                    if seen[w] == stamp[0]:
                        continue
                    seen[w] = stamp[0]
                    if w not in match_r or try_kuhn(match_r[w]):
                        match_r[w] = u
                        return True
                return False

            matching = 0
            for u in verts:
                if color[u] == 0:
                    stamp[0] += 1
                    if try_kuhn(u):
                        matching += 1
            return k - matching

    # Sparse irregular component: relabel by ascending degree so the
    # colouring (which scans bits from low to high) sees the
    # highest complement-degree vertices first.
    cadj = adj
    cp = comp
    cand = cm
    order = [verts[i] for i in sorted(range(k), key=degs.__getitem__)]
    if k >= 25 and 2 * edges <= 17 * k and max(degs) - min(degs) >= 4:
        pos = {v: i for i, v in enumerate(order)}
        nadj = [0] * k
        for i, v in enumerate(order):
            mm = adj[v] & cm
            nm = 0
            while mm:
                b = mm & -mm
                u = b.bit_length() - 1
                mm ^= b
                nm |= 1 << pos[u]
            nadj[i] = nm
        fullk = (1 << k) - 1
        cp = [fullk & ~nadj[i] & ~(1 << i) for i in range(k)]
        cadj = nadj
        cand = fullk
        order = list(range(k))

    # Lower bound: greedy independent set in ascending degree order.
    taken = 0
    best = 0
    for v in order:
        if not cadj[v] & taken:
            taken |= 1 << v
            best += 1

    def expand(cand, depth):
        # Colour-sort cand in the complement graph; a vertex coloured
        # c can extend the current clique (independent set) by at
        # most c, which prunes the branch when depth + c <= best.
        nonlocal best
        ov = []
        oc = []
        ova = ov.append
        oca = oc.append
        color = 0
        p = cand
        while p:
            color += 1
            avail = p
            cls = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                ova(v)
                oca(color)
                cls |= lsb
                avail &= ~(cp[v] | lsb)
            p &= ~cls
        i = len(ov) - 1
        while i >= 0:
            if depth + oc[i] <= best:
                return
            v = ov[i]
            new = cand & cp[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)
            i -= 1

    expand(cand, 0)
    return best


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given by adjacency masks."""
    full = (1 << n) - 1

    # Strip degree <= 1 vertices: each belongs to some maximum
    # independent set, together with excluding its neighbour.  A queue
    # of current leaves keeps this linear instead of rescanning.
    deg = [adj[i].bit_count() for i in range(n)]
    queue = [i for i in range(n) if deg[i] <= 1]
    mask = full
    alpha = 0
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        bit = 1 << v
        if not mask & bit or deg[v] > 1:
            continue
        alpha += 1
        nb = adj[v] & mask
        mask &= ~bit
        if nb:
            # Exclude the leaf's only neighbour; its other neighbours
            # each lose one degree and may become leaves themselves.
            mask &= ~nb
            rest = adj[nb.bit_length() - 1] & mask
            while rest:
                b = rest & -rest
                w = b.bit_length() - 1
                rest ^= b
                deg[w] -= 1
                if deg[w] <= 1:
                    queue.append(w)
    if not mask:
        return n - alpha
    comp = [full & ~adj[i] & ~(1 << i) for i in range(n)]

    # Solve each remaining connected component separately.
    rest = mask
    while rest:
        lsb = rest & -rest
        cm = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                nb |= adj[v]
            frontier = nb & rest & ~cm
            cm |= frontier
        rest &= ~cm
        verts = []
        m = cm
        while m:
            b = m & -m
            verts.append(b.bit_length() - 1)
            m ^= b
        if len(verts) == 1:
            alpha += 1
        else:
            alpha += component_alpha(adj, comp, cm, verts, n)
    return n - alpha


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        seg = nums[idx:idx + 2 * m]
        idx += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
