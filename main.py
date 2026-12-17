"""Exact minimum vertex cover, batches of graphs on at most 40 vertices.

Pipeline per graph: peel leaves (their neighbours are forced into some
minimum cover), split the kernel into components by bitmask frontier
expansion, then dispatch each component: cliques and bare cycles are
answered directly, bipartite components go through Koenig's theorem
(maximum matching), and general components are solved as a maximum
clique of the complement graph with a bit-parallel branch and bound
(greedy colouring bound), since cover = n - independence number.
"""

import os
import sys

sys.setrecursionlimit(10000)
BIT = tuple(1 << i for i in range(40))


def koenig(adj, side_a, side_b, comp):
    """Size of a maximum matching in a bipartite component."""
    if len(side_a) > len(side_b):
        side_a, side_b = side_b, side_a
    partner = {}
    unmatched = []
    for v in side_a:
        rest = adj[v] & comp
        placed = False
        while rest:
            low = rest & -rest
            u = low.bit_length() - 1
            rest ^= low
            if u not in partner:
                partner[u] = v
                placed = True
                break
        if not placed:
            unmatched.append(v)
    total = len(partner)

    def try_augment(v, visited):
        rest = adj[v] & comp
        while rest:
            low = rest & -rest
            u = low.bit_length() - 1
            rest ^= low
            if u in visited:
                continue
            visited.add(u)
            w = partner.get(u)
            if w is None or try_augment(w, visited):
                partner[u] = v
                return True
        return False

    for v in unmatched:
        if total == len(side_a):
            break
        if try_augment(v, set()):
            total += 1
    return total


def independence_number(cadj, verts):
    """Maximum clique of the complement graph (cadj) over verts."""
    full = 0
    for v in verts:
        full |= BIT[v]
    # Two greedy clique seeds, degree order and its reverse.
    ranked = sorted(verts, key=lambda v: -cadj[v].bit_count())
    best = 0
    for seq in (ranked, ranked[::-1]):
        cand = full
        size = 0
        for v in seq:
            if cand & BIT[v]:
                size += 1
                cand &= cadj[v]
                if not cand:
                    break
        if size > best:
            best = size

    def search(depth, cand):
        nonlocal best
        # Colour cand greedily with bit operations: vertices sharing a
        # colour are pairwise non-adjacent in the complement, so any
        # clique uses at most one vertex of each colour.
        order = []
        colour_of = []
        push_v = order.append
        push_c = colour_of.append
        pending = cand
        colour = 0
        while pending:
            colour += 1
            avail = pending
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                push_v(v)
                push_c(colour)
                pending ^= low
                avail &= ~cadj[v]
                avail ^= low
        for i in range(len(order) - 1, -1, -1):
            if depth + colour_of[i] <= best:
                return
            v = order[i]
            narrowed = cand & cadj[v]
            if narrowed:
                search(depth + 1, narrowed)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= BIT[v]

    if best < len(verts):
        search(0, full)
    return best


def cover_size(n, adj):
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= BIT[v]
    answer = 0
    # Leaf peeling until the kernel has minimum degree at least two.
    peeling = True
    while peeling:
        peeling = False
        scan = alive
        while scan:
            low = scan & -scan
            v = low.bit_length() - 1
            scan ^= low
            if not alive & low:
                continue
            neighbours = adj[v] & alive
            if not neighbours:
                alive ^= low
                peeling = True
            elif neighbours & (neighbours - 1) == 0:
                answer += 1
                alive &= ~neighbours
                alive ^= low
                peeling = True
    while alive:
        # One component, grown level by level; even and odd levels
        # form the candidate bipartition.
        frontier = alive & -alive
        comp = 0
        even = 0
        odd = 0
        level = 0
        while frontier:
            comp |= frontier
            if level:
                odd |= frontier
            else:
                even |= frontier
            reached = 0
            scan = frontier
            while scan:
                low = scan & -scan
                reached |= adj[low.bit_length() - 1]
                scan ^= low
            frontier = reached & alive & ~comp
            level ^= 1
        alive &= ~comp
        k = comp.bit_count()
        if k == 1:
            continue
        verts = []
        degree_sum = 0
        scan = comp
        while scan:
            low = scan & -scan
            v = low.bit_length() - 1
            scan ^= low
            verts.append(v)
            degree_sum += (adj[v] & comp).bit_count()
        edges = degree_sum // 2
        if edges == k * (k - 1) // 2:
            answer += k - 1
        elif edges == k:
            answer += (k + 1) // 2
        elif edges <= k * k // 4 and _bipartite(adj, even, odd):
            side_a = [v for v in verts if even & BIT[v]]
            side_b = [v for v in verts if odd & BIT[v]]
            answer += koenig(adj, side_a, side_b, comp)
        else:
            cadj = [0] * n
            for v in verts:
                cadj[v] = comp & ~adj[v] & ~BIT[v]
            answer += k - independence_number(cadj, verts)
    return answer


def _bipartite(adj, even, odd):
    for part in (even, odd):
        scan = part
        while scan:
            low = scan & -scan
            if adj[low.bit_length() - 1] & part:
                return False
            scan ^= low
    return True


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    pos = 1
    lines = []
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        stop = pos + 2 * m
        for u, v in zip(numbers[pos:stop:2], numbers[pos + 1:stop:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        pos = stop
        lines.append(str(cover_size(n, adj)))
    return "\n".join(lines) + "\n"


def main():
    if "MAKEFUN_INPUT_DIR" in os.environ:
        names = sorted(
            f for f in os.listdir(os.environ["MAKEFUN_INPUT_DIR"])
            if f.endswith(".in")
        )
        name = names[0]
        with open(os.path.join(os.environ["MAKEFUN_INPUT_DIR"], name), "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out"
        with open(os.environ['MAKEFUN_OUTPUT_DIR'] + '/' + out_name, 'w') as fh:
            fh.write(solve(data))
    elif os.path.isdir("/input") and os.listdir("/input"):
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out"
        with open('/output/' + out_name, 'w') as fh:
            fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
