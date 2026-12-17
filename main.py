"""Exact minimum vertex cover size for batches of small graphs.

Answer = N - alpha, where alpha is the maximum independent set size.
After stripping degree <= 1 vertices (each belongs to some maximum
independent set) the remaining graph is split into components, and
alpha is found per component by whichever exact method fits it best:

- sparse components are checked for bipartiteness; if bipartite,
  Koenig's theorem gives alpha = k - (maximum matching);
- cubic components use branch-and-reduce with degree-2 folding;
- everything else uses Tomita BBMC (maximum clique branch and bound
  on the complement graph, greedy colouring as the bound), with the
  component first relabelled in reverse max-degree peeling order
  (sparse irregular components keep ascending-degree order) so the
  colouring bound is much tighter.  The colour-sort only records
  vertices whose colour can still branch.

All graph state is held in Python integer bitmasks.
"""

import os
import sys

RELABEL_MIN = 24
BR_CUBIC = True
BITS = tuple(1 << i for i in range(256))


def alpha_br(adj, cm, verts, degs, n):
    """MIS size via branch-and-reduce with degree-2 folding."""
    # greedy LB ascending degree
    order = [verts[i] for i in sorted(range(len(verts)), key=degs.__getitem__)]
    taken = 0
    best = 0
    for v in order:
        if not adj[v] & taken:
            taken |= 1 << v
            best += 1
    deg0 = [0] * n
    for v, d in zip(verts, degs):
        deg0[v] = d

    def rec(mask, cur, adj, deg):
        nonlocal best
        while mask:
            if cur + mask.bit_count() <= best:
                return
            m = mask
            bv = -1
            bd = -1
            low = -1
            lowd = 99
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = deg[v]
                if d < lowd:
                    lowd = d
                    low = v
                if d > bd:
                    bd = d
                    bv = v
            if lowd <= 1:
                rem = (adj[low] & mask) | (1 << low)
                cur += 1
                mask &= ~rem
                r = rem
                while r:
                    b = r & -r
                    x = b.bit_length() - 1
                    r ^= b
                    nb = adj[x] & mask
                    while nb:
                        bb = nb & -nb
                        w = bb.bit_length() - 1
                        nb ^= bb
                        deg[w] -= 1
                continue
            if lowd == 2:
                v = low
                nb = adj[v] & mask
                b1 = nb & -nb
                a = b1.bit_length() - 1
                bb = (nb ^ b1).bit_length() - 1
                if adj[a] >> bb & 1:
                    rem = nb | (1 << v)
                    cur += 1
                    mask &= ~rem
                    r = rem
                    while r:
                        b = r & -r
                        x = b.bit_length() - 1
                        r ^= b
                        nn = adj[x] & mask
                        while nn:
                            bbb = nn & -nn
                            w = bbb.bit_length() - 1
                            nn ^= bbb
                            deg[w] -= 1
                    continue
                adj = adj[:]
                newnb = ((adj[a] | adj[bb]) & mask) & ~(nb | (1 << v))
                nn = newnb
                while nn:
                    b = nn & -nn
                    w = b.bit_length() - 1
                    nn ^= b
                    old = adj[w]
                    deg[w] -= ((old >> a) & 1) + ((old >> bb) & 1) - 1
                    adj[w] = (old & ~nb) | (1 << v)
                adj[v] = newnb
                deg[v] = newnb.bit_count()
                mask &= ~nb
                cur += 1
                continue
            break
        if not mask:
            if cur > best:
                best = cur
            return
        v = bv
        bit = 1 << v
        rem = (adj[v] & mask) | bit
        mask2 = mask & ~rem
        deg2 = deg[:]
        r = rem
        while r:
            b = r & -r
            x = b.bit_length() - 1
            r ^= b
            nn = adj[x] & mask2
            while nn:
                bb = nn & -nn
                w = bb.bit_length() - 1
                nn ^= bb
                deg2[w] -= 1
        rec(mask2, cur + 1, adj, deg2)
        mask3 = mask & ~bit
        deg3 = deg[:]
        nn = adj[v] & mask3
        while nn:
            bb = nn & -nn
            w = bb.bit_length() - 1
            nn ^= bb
            deg3[w] -= 1
        rec(mask3, cur, adj, deg3)

    rec(cm, 0, list(adj), deg0)
    return best


def component_alpha(adj, comp, cm, verts, n, deg_hint=None):
    k = len(verts)
    if deg_hint is not None:
        degs = [deg_hint[v] for v in verts]
    else:
        degs = [(adj[v] & cm).bit_count() for v in verts]
    edges = sum(degs) // 2

    if edges <= 3 * k:
        # Bitmask BFS bipartition: part[side] masks, frontier expansion
        # touches each vertex once.
        part = [1 << verts[0], 0]
        seen_mask = part[0]
        frontier = part[0]
        side = 0
        bipartite = True
        while frontier:
            nb_all = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                nb_all |= adj[v]
            if nb_all & part[side]:
                bipartite = False
                break
            nb = nb_all & cm & ~seen_mask
            part[side ^ 1] |= nb
            seen_mask |= nb
            frontier = nb
            side ^= 1
        if bipartite:
            color = [0] * n
            m = part[1]
            while m:
                b = m & -m
                color[b.bit_length() - 1] = 1
                m ^= b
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

    if BR_CUBIC and k >= 20 and max(degs) <= 3:
        return alpha_br(adj, cm, verts, degs, n)

    cadj = adj
    cp = comp
    cand = cm
    best = 0
    if k >= RELABEL_MIN and edges <= 5 * k:
        pos = [0] * n
        nadj = [0] * k
        if 2 * edges <= 17 * k and max(degs) - min(degs) >= 4:
            # Sparse irregular: ascending-degree order (as original);
            # peel overhead does not pay here.
            order = [verts[i] for i in sorted(range(k), key=degs.__getitem__)]
            for i, v in enumerate(order):
                pos[v] = i
            for u in verts:
                m = adj[u] & cm & ~((1 << (u + 1)) - 1)
                iu = pos[u]
                while m:
                    b = m & -m
                    v = b.bit_length() - 1
                    m ^= b
                    iv = pos[v]
                    nadj[iu] |= 1 << iv
                    nadj[iv] |= 1 << iu
        else:
            # Reverse max-degree peeling order: repeatedly remove a
            # maximum-degree (within remaining) vertex, then label in
            # reverse removal order.  The neighbour loop touches each
            # edge exactly once and records it for the relabelling.
            deg = [-1] * n
            for v, d in zip(verts, degs):
                deg[v] = d
            peel = []
            eu = []
            ev = []
            mask = cm
            for _ in range(k):
                v = deg.index(max(deg))
                peel.append(v)
                deg[v] = -1
                mask &= ~(1 << v)
                nb = adj[v] & mask
                while nb:
                    b = nb & -nb
                    u = b.bit_length() - 1
                    nb ^= b
                    deg[u] -= 1
                    eu.append(v)
                    ev.append(u)
            for i, v in enumerate(reversed(peel)):
                pos[v] = i
            for u, v in zip(eu, ev):
                iu = pos[u]
                iv = pos[v]
                nadj[iu] |= 1 << iv
                nadj[iv] |= 1 << iu
        fullk = (1 << k) - 1
        cp = tuple(fullk & ~nadj[i] & ~(1 << i) for i in range(k))
        cadj = nadj
        cand = fullk
        # Greedy LB in label (peel-reversed) order and in ascending
        # degree order; keep the better.
        taken = 0
        for v in range(k):
            if not cadj[v] & taken:
                taken |= 1 << v
                best += 1
        ndegs = [0] * k
        for v, d in zip(verts, degs):
            ndegs[pos[v]] = d
        taken = 0
        c = 0
        for v in sorted(range(k), key=ndegs.__getitem__):
            if not cadj[v] & taken:
                taken |= 1 << v
                c += 1
        if c > best:
            best = c
    else:
        if cp is None:
            full = (1 << n) - 1
            cp = [full & ~adj[i] & ~(1 << i) for i in range(n)]
        taken = 0
        for v in [verts[i] for i in sorted(range(k), key=degs.__getitem__)]:
            if not cadj[v] & taken:
                taken |= 1 << v
                best += 1

    bits = BITS

    def expand(cand, depth):
        nonlocal best
        t = best - depth
        ov = []
        starts = []
        ova = ov.append
        color = 0
        p = cand
        while p:
            color += 1
            avail = p
            cls = 0
            if color > t:
                starts.append(len(ov))
                while avail:
                    lsb = avail & -avail
                    v = lsb.bit_length() - 1
                    ova(v)
                    cls |= lsb
                    avail &= ~(cp[v] | lsb)
            else:
                while avail:
                    lsb = avail & -avail
                    v = lsb.bit_length() - 1
                    cls |= lsb
                    avail &= ~(cp[v] | lsb)
            p &= ~cls
        i = len(ov) - 1
        ci = len(starts) - 1
        while i >= 0:
            while i < starts[ci]:
                ci -= 1
            if depth + t + 1 + ci <= best:
                return
            v = ov[i]
            new = cand & cp[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~bits[v]
            i -= 1

    expand(cand, 0)
    return best


def cover_size(n, adj):
    full = (1 << n) - 1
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
    comp = None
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
            alpha += component_alpha(adj, comp, cm, verts, n, deg)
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
