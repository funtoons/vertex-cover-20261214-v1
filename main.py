import os
import sys

sys.setrecursionlimit(10000)

BITS = [1 << i for i in range(40)]


def alpha(adj, cadj, mask):
    """Size of a maximum independent set inside mask.

    Maximum clique search (Tomita-style branch and bound with a greedy
    colouring bound) on the complement graph, restricted to mask.
    """
    # Greedy lower bound: repeatedly take a minimum-degree vertex.
    best = 0
    m = mask
    while m:
        bv = -1
        bd = 99
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & m).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        best += 1
        m &= ~(adj[bv] | BITS[bv])

    bits = BITS

    def expand(P, depth):
        nonlocal best
        order = []
        bounds = []
        oappend = order.append
        bappend = bounds.append
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oappend(v)
                bappend(color)
                p &= ~lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~bits[v]

    expand(mask, 0)
    return best


def bipartite_cover(n, adj):
    """Minimum vertex cover size if the graph is bipartite, else None.

    Koenig's theorem: it equals the size of a maximum matching, found
    here with Kuhn's augmenting-path search.
    """
    color = [-1] * n
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        frontier = BITS[s]
        visited = frontier
        c = 0
        while frontier:
            f = frontier
            nb = 0
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                if adj[v] & frontier:
                    return None
                nb |= adj[v]
            nxt = nb & ~visited
            mm = nxt
            while mm:
                lsb = mm & -mm
                color[lsb.bit_length() - 1] = c ^ 1
                mm ^= lsb
            visited |= nxt
            frontier = nxt
            c ^= 1
    match_to = [-1] * n

    def try_k(u, vis):
        mm = adj[u]
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if vis[v]:
                continue
            vis[v] = True
            if match_to[v] < 0 or try_k(match_to[v], vis):
                match_to[v] = u
                return True
        return False

    matching = 0
    for u in range(n):
        if color[u] == 0 and try_k(u, [False] * n):
            matching += 1
    return matching


def solve_graph(n, adj):
    degs = [a.bit_count() for a in adj]
    if n >= 20 and sum(degs) <= 14 * n:
        cover = bipartite_cover(n, adj)
        if cover is not None:
            return cover
        if max(degs) - min(degs) >= 3:
            # Relabel by increasing degree: the colouring bound in the
            # clique search gets noticeably tighter on irregular graphs.
            order = sorted(range(n), key=degs.__getitem__)
            pos = [0] * n
            for i, v in enumerate(order):
                pos[v] = i
            relabelled = [0] * n
            for i, v in enumerate(order):
                mm = adj[v]
                nm = 0
                while mm:
                    lsb = mm & -mm
                    nm |= BITS[pos[lsb.bit_length() - 1]]
                    mm ^= lsb
                relabelled[i] = nm
            adj = relabelled
    full = (1 << n) - 1
    cadj = [full & ~adj[i] & ~BITS[i] for i in range(n)]
    total_alpha = 0
    seen = 0
    for s in range(n):
        if (seen >> s) & 1:
            continue
        # Connected component of s (bitmask BFS).
        comp = BITS[s]
        frontier = comp
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nb & ~comp
            comp |= frontier
        seen |= comp
        # Leaf / isolated reduction: some maximum independent set contains
        # every leaf (and isolated vertex) we strip, removing its neighbour.
        mask = comp
        while mask:
            leaf = -1
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                if (adj[v] & mask).bit_count() <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            total_alpha += 1
            mask &= ~(adj[leaf] | BITS[leaf])
        if mask:
            total_alpha += alpha(adj, cadj, mask)
    return n - total_alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [x for x in os.listdir(in_dir) if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        out.append(str(solve_graph(n, adj)))
    text = "\n".join(out) + "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
