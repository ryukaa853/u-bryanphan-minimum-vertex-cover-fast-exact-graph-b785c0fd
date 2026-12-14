"""Exact minimum vertex cover for batches of graphs with N <= 40.

Strategy (chosen by benchmarking two exact solvers against each other
on random-regular, G(n, p), bipartite, planted-cover and circulant
batches: the complement-clique search below beat an independent-set
branch and bound with a clique-cover bound on every family except
very sparse G(n, p), where the leaf reduction closes the gap):

* Adjacency is stored as Python-int bitmasks, so duplicate or reversed
  edges collapse for free.
* Each graph is split into connected components in one frontier
  expansion that also two-colours the component level by level; the
  answer is the sum over components.
* A bipartite component is solved exactly in polynomial time by
  Koenig's theorem: minimum vertex cover = maximum matching (Kuhn
  augmenting paths from the smaller colour class).
* A non-bipartite component is solved through its complement:
  minimum vertex cover = N - alpha(G), and a maximum independent set
  of G is a maximum clique of the complement graph.  Sparse components
  first shed leaves (some optimum independent set contains every
  degree-1 vertex, so take it and drop it with its neighbour), then a
  bitset Tomita-style maximum-clique search (BBMC) runs on the
  complement; its greedy colouring classes are cliques of G, which is
  exactly the classic clique-cover bound on alpha(G).

Reads the single batch file in /input and writes one integer per graph
to the matching file in /output.
"""

import os


def matching_size(adj, left_mask, right_mask):
    """Maximum bipartite matching size (Kuhn's algorithm).

    Augments from the smaller colour class; ``match_right`` maps a
    right vertex to the left vertex matched to it, and ``seen`` is a
    timestamp array so each augmenting search allocates nothing.
    """
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    match_right = [-1] * len(adj)
    seen = [0] * len(adj)
    stamp = 0

    def augment(u):
        nbrs = adj[u] & right_mask
        while nbrs:
            bit = nbrs & -nbrs
            v = bit.bit_length() - 1
            nbrs ^= bit
            if seen[v] == stamp:
                continue
            seen[v] = stamp
            if match_right[v] < 0 or augment(match_right[v]):
                match_right[v] = u
                return True
        return False

    matching = 0
    m = left_mask
    while m:
        bit = m & -m
        stamp += 1
        if augment(bit.bit_length() - 1):
            matching += 1
        m ^= bit
    return matching


def greedy_independent(adj, cand):
    """Greedy independent set size, always taking a minimum-degree vertex.

    This is the initial lower bound for the clique search; on many
    planted or dense instances it is already optimal and the search
    then only has to prove it.
    """
    size = 0
    p = cand
    while p:
        best_v = -1
        best_d = 100
        q = p
        while q:
            bit = q & -q
            v = bit.bit_length() - 1
            d = (adj[v] & p).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
            q ^= bit
        size += 1
        p &= ~(adj[best_v] | (1 << best_v))
    return size


def alpha(adj, comp, degree_sum):
    """Exact maximum independent set size of one component."""
    taken = 0
    # Leaf reduction pays off only on sparse components; on denser ones
    # the scan costs more than the search it saves (measured).
    if degree_sum <= 6 * comp.bit_count():
        p = comp
        while True:
            reduced = False
            q = p
            while q:
                bit = q & -q
                v = bit.bit_length() - 1
                nbrs = adj[v] & p
                d = nbrs.bit_count()
                if d == 0:
                    taken += 1
                    p ^= bit
                    reduced = True
                elif d == 1:
                    taken += 1
                    p &= ~(bit | nbrs)
                    reduced = True
                    break
                q ^= bit
            if not reduced:
                break
        comp = p
        if not comp:
            return taken

    # Complement adjacency inside the component (no self loops), as a
    # plain list indexed by vertex: list indexing beat a dict here.
    cadj = [0] * len(adj)
    m = comp
    while m:
        bit = m & -m
        v = bit.bit_length() - 1
        cadj[v] = comp & ~adj[v] & ~bit
        m ^= bit

    best = greedy_independent(adj, comp)

    def expand(p, depth):
        nonlocal best
        # Greedy colouring of the complement.  A colour class of the
        # complement is a clique of G, so the colour number of a vertex
        # bounds any clique through it (Tomita bound).
        order = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest ^= bit
                avail &= ~cadj[v]
                avail &= rest
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~(1 << v)

    expand(comp, 0)
    return taken + best


def solve_graph(n, adj):
    """Minimum vertex cover size of one graph given by adjacency masks."""
    remaining = (1 << n) - 1
    # Isolated vertices never belong to a cover.
    m = remaining
    while m:
        bit = m & -m
        if not adj[bit.bit_length() - 1]:
            remaining ^= bit
        m ^= bit

    total = 0
    while remaining:
        # Extract one connected component by frontier expansion.  The
        # BFS levels are a two-colouring: an edge inside one level is
        # exactly an odd cycle, i.e. the component is not bipartite.
        seed = remaining & -remaining
        comp = seed
        colour = [seed, 0]
        frontier = seed
        side = 0
        bipartite = True
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                nxt |= adj[bit.bit_length() - 1]
                f ^= bit
            if nxt & frontier:
                bipartite = False
            nxt &= remaining & ~comp
            colour[side ^ 1] |= nxt
            comp |= nxt
            frontier = nxt
            side ^= 1
        remaining &= ~comp

        if bipartite:
            total += matching_size(adj, colour[0], colour[1])
        else:
            size = comp.bit_count()
            degree_sum = 0
            q = comp
            while q:
                bit = q & -q
                degree_sum += adj[bit.bit_length() - 1].bit_count()
                q ^= bit
            total += size - alpha(adj, comp, degree_sum)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    # Iterating the parsed ints measured faster than index arithmetic
    # on dense batches (about 17 ms vs 20 ms per 64-graph batch).
    ints = iter(list(map(int, data.split())))
    t = next(ints)
    answers = []
    for _ in range(t):
        n = next(ints)
        m = next(ints)
        adj = [0] * n
        for _ in range(m):
            u = next(ints)
            v = next(ints)
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
