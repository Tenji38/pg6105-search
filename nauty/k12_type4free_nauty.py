#!/usr/bin/env python3
"""
Classify the one-factorizations of K12 without a Hamiltonian pair (type 4)
that contain a fixed one-factor, up to isomorphism, with nauty (pynauty).

Setting (same labels as the pg(6,10,5) search):
  K14 has vertices 0..13 (written 0..9, A..D).
  The point 01 is fixed; the lines through 01 give a one-factorization of
  K12 on the vertices 2..13.  L0 = {01,23,45,67,89,AB,CD} is fixed, so the
  one-factor F0 = {23,45,67,89,AB,CD} is fixed.

Modes:
  (default)        enumerate all such one-factorizations independently
  --input FILE     read the 11 lines through 01 produced by the search;
                   one completion per line, 77 tokens (11 lines x 7 edges),
                   each token a two-character hex edge such as 01, 2B, CD

Isomorphism test:
  A one-factorization F = {F_1,...,F_11} is encoded as a graph with
    12 vertex nodes, 11 factor nodes, 66 edge nodes;
  the edge node of xy (in factor F_i) is adjacent to x, y and F_i.
  Graph isomorphisms are exactly the isomorphisms of one-factorizations,
  and |Aut(graph)| = |Aut(F)|.

For one representative of each class, the program also prints the sizes of
the orbits of Aut(F) on the 12 vertices, whether Aut(F) is doubly transitive
on the vertices, the numbers of elements of each order, and the cycle types
of the unions of two factors (for example 6+6: two cycles of length 6).

Requires: pip install pynauty
Usage:   python3 k12_type4free_nauty.py [--input FILE] [--dump FILE]
"""
import sys
import time
import math
import argparse
from collections import Counter

import pynauty

V = list(range(2, 14))            # vertices of K12
NV = 12
LOC = {v: i for i, v in enumerate(V)}
EDGES = [(a, b) for i, a in enumerate(V) for b in V[i + 1:]]
EID = {e: k for k, e in enumerate(EDGES)}
HEX = "0123456789ABCD"


def eid(a, b):
    return EID[(a, b) if a < b else (b, a)]


def matchings(vs):
    """All perfect matchings of the vertex list vs, as lists of pairs."""
    if not vs:
        yield []
        return
    a = vs[0]
    for j in range(1, len(vs)):
        b = vs[j]
        rest = vs[1:j] + vs[j + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def partner_map(m):
    p = {}
    for a, b in m:
        p[a] = b
        p[b] = a
    return p


def is_hamiltonian_pair(p, q):
    """p, q: partner maps of two edge-disjoint perfect matchings.
    True iff their union is one 12-cycle (type 4)."""
    x = V[0]
    steps = 0
    while True:
        x = q[p[x]]
        steps += 1
        if x == V[0]:
            break
    return steps == NV // 2


def mask(m):
    s = 0
    for a, b in m:
        s |= 1 << eid(a, b)
    return s


# ---------------------------------------------------------------- enumerate
def enumerate_type4free():
    F0 = [(2, 3), (4, 5), (6, 7), (8, 9), (10, 11), (12, 13)]
    p0, m0 = partner_map(F0), mask(F0)
    allm = list(matchings(V))
    assert len(allm) == 10395
    # candidates: disjoint from F0 and not Hamiltonian with F0,
    # grouped by the partner of vertex 2 (each factor contains one edge at 2)
    cand = {b: [] for b in range(4, 14)}
    for m in allm:
        mk = mask(m)
        if mk & m0:
            continue
        p = partner_map(m)
        if is_hamiltonian_pair(p0, p):
            continue
        cand[p[2]].append((mk, p, m))
    order = list(range(4, 14))
    sols = []
    chosen = []

    def rec(k, used):
        if k == len(order):
            sols.append([F0] + [c[2] for c in chosen])
            return
        for mk, p, m in cand[order[k]]:
            if mk & used:
                continue
            if any(is_hamiltonian_pair(c[1], p) for c in chosen):
                continue
            chosen.append((mk, p, m))
            rec(k + 1, used | mk)
            chosen.pop()

    rec(0, m0)
    return sols


# ---------------------------------------------------------------- read input
def read_input(path):
    sols = []
    for ln, line in enumerate(open(path), 1):
        tok = line.split()
        if not tok:
            continue
        if len(tok) != 77:
            sys.exit("line %d: expected 77 edges, got %d" % (ln, len(tok)))
        edges = [(HEX.index(t[0].upper()), HEX.index(t[1].upper())) for t in tok]
        F = []
        for i in range(11):
            line_edges = [tuple(sorted(e)) for e in edges[7 * i:7 * i + 7]]
            if (0, 1) not in line_edges:
                sys.exit("line %d: line %d does not contain 01" % (ln, i + 1))
            F.append([e for e in line_edges if e != (0, 1)])
        sols.append(F)
    return sols


def check_type4free_factorization(F):
    """Check that F is a one-factorization of K12 on 2..13 with no type-4 pair."""
    seen = 0
    for f in F:
        assert sorted(v for e in f for v in e) == V, "not a perfect matching"
        mk = mask(f)
        assert not (mk & seen), "factors share an edge"
        seen |= mk
    assert seen == (1 << 66) - 1, "edges not covered"
    ps = [partner_map(f) for f in F]
    for i in range(11):
        for j in range(i + 1, 11):
            assert not is_hamiltonian_pair(ps[i], ps[j]), "type-4 pair"


# ---------------------------------------------------------------- nauty
def to_graph(F):
    n = NV + 11 + 66
    adj = {v: [] for v in range(n)}
    node = NV + 11
    for i, f in enumerate(F):
        for a, b in f:
            adj[node] = [LOC[a], LOC[b], NV + i]
            node += 1
    assert node == n
    coloring = [set(range(NV)), set(range(NV, NV + 11)), set(range(NV + 11, n))]
    return pynauty.Graph(n, directed=False, adjacency_dict=adj,
                         vertex_coloring=coloring)


def aut_order(g):
    _, s1, s2, _, _ = pynauty.autgrp(g)
    return int(round(s1 * 10 ** s2))


# ---------------------------------------------------------------- details of a class
def group_on_vertices(gens):
    """All elements of the group generated by gens, as permutations of the 12 vertex nodes."""
    ident = tuple(range(NV))
    elems = {ident}
    frontier = [ident]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                hg = tuple(h[g[i]] for i in range(NV))
                if hg not in elems:
                    elems.add(hg)
                    new.append(hg)
        frontier = new
    return elems


def perm_order(g):
    seen = [False] * NV
    o = 1
    for s in range(NV):
        if seen[s]:
            continue
        L = 0
        x = s
        while not seen[x]:
            seen[x] = True
            x = g[x]
            L += 1
        o = o * L // math.gcd(o, L)
    return o


def pair_types(F):
    """Cycle types of the unions of two factors, written as lengths, e.g. '6+6'."""
    ps = [partner_map(f) for f in F]
    cnt = Counter()
    for i in range(11):
        for j in range(i + 1, 11):
            seen = set()
            lens = []
            for s in V:
                if s in seen:
                    continue
                x = s
                L = 0
                while True:
                    seen.add(x)
                    y = ps[i][x]
                    seen.add(y)
                    L += 2
                    x = ps[j][y]
                    if x == s:
                        break
                lens.append(L)
            cnt["+".join(str(L) for L in sorted(lens, reverse=True))] += 1
    return cnt


def describe(F):
    g = to_graph(F)
    gens, s1, s2, orbits, _ = pynauty.autgrp(g)
    order = int(round(s1 * 10 ** s2))
    G = group_on_vertices([tuple(x[i] for i in range(NV)) for x in gens])
    # the action on the vertices is faithful: an automorphism fixing all vertex
    # nodes fixes every edge node, hence every factor node
    assert len(G) == order
    orbit_sizes = sorted(Counter(orbits[:NV]).values())
    doubly = len({(h[0], h[1]) for h in G}) == NV * (NV - 1)
    orders = Counter(perm_order(h) for h in G)
    return order, orbit_sizes, doubly, orders, pair_types(F)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", help="file with the 11 lines through 01 per completion")
    ap.add_argument("--dump", help="write the enumerated completions in the --input format")
    args = ap.parse_args()

    t0 = time.time()
    if args.input:
        sols = read_input(args.input)
        src = args.input
    else:
        sols = enumerate_type4free()
        src = "independent enumeration"
    t1 = time.time()
    print("source: %s" % src)
    print("number of one-factorizations: %d  (%.1f s)" % (len(sols), t1 - t0))

    F0 = sorted([(2, 3), (4, 5), (6, 7), (8, 9), (10, 11), (12, 13)])
    for F in sols:
        check_type4free_factorization(F)
        assert any(sorted(f) == F0 for f in F), "F0 missing"
    print("all checked: one-factorizations of K12, contain F0, no type-4 pair")

    if args.dump:
        with open(args.dump, "w") as out:
            for F in sols:
                toks = []
                for f in F:
                    toks.append("01")
                    toks += ["%s%s" % (HEX[a], HEX[b]) for a, b in sorted(f)]
                out.write(" ".join(toks) + "\n")
        print("dumped to %s" % args.dump)

    classes = {}          # certificate -> [|Aut|, count, first index]
    for idx, F in enumerate(sols):
        g = to_graph(F)
        cert = pynauty.certificate(g)
        if cert not in classes:
            classes[cert] = [aut_order(g), 0, idx]
        classes[cert][1] += 1
    t2 = time.time()

    print("isomorphism classes: %d  (%.1f s)" % (len(classes), t2 - t1))
    print("%8s %10s %22s" % ("|Aut|", "count", "12!/(945|Aut|)"))
    total = 0
    for a, c, _ in sorted(classes.values(), reverse=True):
        expect = math.factorial(12) // (945 * a)
        print("%8d %10d %22d %s" % (a, c, expect, "ok" if c == expect else "MISMATCH"))
        total += c
    print("%8s %10d" % ("total", total))

    print("\ndetails of one representative of each class:")
    for a, c, idx in sorted(classes.values(), reverse=True):
        order, sizes, doubly, orders, types = describe(sols[idx])
        print("|Aut| = %d" % order)
        print("  orbit sizes on the 12 vertices: %s" % sizes)
        print("  doubly transitive on the vertices: %s" % ("yes" if doubly else "no"))
        print("  numbers of elements of each order: %s"
              % ", ".join("%d: %d" % (k, v) for k, v in sorted(orders.items())))
        print("  cycle types of the unions of two factors (55 pairs): %s"
              % ", ".join("%s: %d" % (k, v) for k, v in sorted(types.items())))
    print("pynauty version:", getattr(pynauty, "__version__", "?"))


if __name__ == "__main__":
    main()
