#!/usr/bin/env python3
"""Check the metric minimum latency certificate and finite examples.

Run with python3 -I -B verify.py. The numerical certificate uses exact
fractions. The graph and matching routines exercise small instances only.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

q = Q(7, 2)
epsilon = Q(1, 10**6)
delta = Q(1, 40)
K0 = q*q/(1-q*delta)
rho = (K0-q+Q(1, 6))/(K0+q-Q(1, 6))
w = Q(".281")
z = 1-2*w
alpha, beta, mu = Q(".1198"), Q(".0725"), Q(".012")
Aquad = z*delta*(K0+q-Q(1, 6))/(1-rho)
cutoff = Q(39, 25)


def upper_decimal(x, places=12):
    base = 10**places
    m = -((-x.numerator * base)//x.denominator)
    assert Q(m-1, base) < x <= Q(m, base)
    return f"{m//base}.{m%base:0{places}d}"


def theta(B):
    return min(Q(1, 2), (B+q*q/2)/(3*B+q*q/2+2))


def omission(r):
    return delta*max(r-rho, 0)/(1-rho)


def parity_gains(xi, d):
    return (max(0, 1-2*xi-d)*Q(1, 6), max(0, 1-2*xi-3*d)*Q(1, 6))


def log_bounds(x):
    """Enclose log(x) from both sides by the series in Section 8."""
    y = (x-1)/(x+1)
    assert 0 < y < 1
    lo = 2*sum(y**(2*i+1)/(2*i+1) for i in range(32))
    return lo, lo + 2*y**65/(65*(1-y*y))


def check_vertices():
    """Recover the four affine forms in (20) from the entire subdivision."""
    # Each boundary has the form a*x + b*d = c.
    lines = [(1, 0, 0), (1, 0, 1), (0, 1, 0), (0, 1, 1),
             (2, 1, 1), (2, 3, 1)]
    vertices = set()
    for (a, b, c), (f, g, h) in combinations(lines, 2):
        det = a*g-b*f
        if det:
            x, d = Q(c*g-b*h, det), Q(a*h-c*f, det)
            if 0 <= x <= 1 and 0 <= d <= 1:
                vertices.add((x, d))
    assert len(vertices) == 6
    forms = set()
    for x, d in vertices:
        C, E = parity_gains(x, d)
        coef = z*C+w*E
        # Coefficients of 1, R and theta, respectively.
        forms.add((coef+w*d, coef, w*(cutoff+1)*x))
    candidates = {((1-w)/6, (1-w)/6, 0), (z/9+w/3, z/9, 0),
                  (w, 0, 0), (0, 0, 32*w/25)}
    assert candidates <= forms
    for form in forms:
        assert any(all(a <= b for a, b in zip(other, form)) for other in candidates)
    print("Subdivision vertices and sufficient affine forms", len(vertices), len(candidates))


def arithmetic():
    assert 0 < w < Q(1, 2) and 2*w+z == 1
    assert cutoff+1-q*(cutoff-1) == Q(3, 5)
    assert q*q/2 == Q(49, 8) and q*q/2 > 1
    assert 0 < delta < 1/q and 0 < rho < 1
    assert delta+2*delta/(1-rho) < 1
    assert (q-Q(1, 6))*(1-delta) > q/2
    assert K0 == q*q+q*delta*K0
    assert (K0, rho, Aquad) == (Q(980, 73), Q(221, 367), Q(134689, 292000))
    assert 1-delta-2*delta/(1-rho) == Q(62, 73)
    assert (1-delta)*(1-1/(6*q)) == Q(13, 14)
    assert z*delta*(q*q/2+q-Q(1, 6)) == Q(16571, 160000)
    assert z*delta*(q*q/2+q-Q(1, 6)) > beta
    # Formula for theta, as a polynomial identity after clearing denominators.
    assert Q(65, 24)*3 == q*q/2+2
    assert Q(65, 24)+3*Q(41, 36) == q*q/2
    gamma = w*(1+cutoff)/2
    assert gamma == 32*w/25
    c0 = Q(".07495")
    assert 0 < c0**2 < 4*gamma*Q(41, 36)*mu/q
    for r, y in [(Q(0), Q(0)), (Q(16, 25), Q(4, 5)), (Q(1), Q(1))]:
        assert y*y == r
        if r < 1:
            assert 5*r/4 == y
        if r > 0:
            assert (5*r+4)/9 == y
    for r in [Q(0), Q(1)]:
        assert min((1-w)*(1+r)/6, w) >= alpha+(beta+mu)*r
    bstar = beta+mu+65*mu/(24*q)
    rows = [(3*w/5-alpha, beta, ".002"),
            (z/9+w/3-alpha, beta+mu-z/9, ".0002"),
            (gamma/2-alpha, beta+mu, ".005"),
            (gamma/3-alpha, bstar-5*c0/4, ".00003"),
            (gamma/3+4*c0/9-alpha, bstar-5*c0/9, ".0005")]
    margins = []
    for a, b, floor in rows:
        assert b >= 0
        margin = a-b*rho-b*b/(4*Aquad)
        assert margin > Q(floor) > 0
        margins.append(margin)
    print("Five positive square-completion margins", *(str(x) for x in margins))
    assert (q-1)/(q+1) == Q(5, 9)
    lo, hi = log_bounds(q)
    assert Q("1.252762968") < lo < hi < Q("1.252762969")
    # Short certificate in Section 6.1, which bypasses omissions entirely.
    assert 3*w/5 >= alpha and (z+w)/6 > alpha
    assert w/2-z/6 > 0 and 64*w/75-(z+w)/3 > 0
    short = (1+epsilon)*(q+1-alpha)/lo
    assert short < Q("3.496435072200") < Q("3.497")
    print("Section 6.1 ceiling with scaling", upper_decimal(short))
    k = q+1-alpha-beta/q
    assert k == Q(76291, 17500)
    factor = (1+epsilon)*k
    lower, upper = factor/hi, factor/lo
    assert Q("3.479900175375871") < lower < upper < Q("3.479900175375872")
    assert upper < factor/Q("1.252762968") < Q("3.4799002") < Q("3.48")
    # The two endpoints must give the same seven-place upward rounding.
    rounded = upper_decimal(upper, 7)
    assert rounded == upper_decimal(lower, 7) == "3.4799002"
    print("Approximation factor with scaling <", rounded, "< 3.48")
    check_vertices()
    # Evaluate the four terms of (20) at additional parameter values.
    for r, B in product((Q(0), rho, Q(1)), (Q(0), q, 4*q, 10**5*q)):
        vals = []
        for x, d in [(0, 0), (0, Q(1, 3)), (0, 1), (Q(1, 2), 0)]:
            C, E = parity_gains(x, d)
            vals.append(z*C*(1+r)+w*(d+E*(1+r)+(cutoff+1)*theta(B)*x))
        assert vals == [(1-w)*(1+r)/6, z*(1+r)/9+w/3, w, gamma*theta(B)]
        assert min(vals)+Aquad*max(0, r-rho)**2 >= alpha+beta*r+mu*r*(1-B/q)
    # The classical spacing bound and the limits of the simpler estimates.
    x = Q("3.591")
    assert log_bounds(x)[1] < 1+1/x
    w0, best = Q(25, 89), Q(32, 267)
    assert best == (1-w0)/6 == 32*w0/75 < 3*w0/5
    assert w0/2 > (1-2*w0)/6 and 64*w0/75 == (1-w0)/3
    assert (q+1-best)/Q("1.252762969") > Q("3.496")
    assert Q(2*(2+2), 2) == 4 > 1*(2+1)
    tree = [(3, 0), (3, 1), (3, 2)]
    for opened in (False, True):
        walk = [(0, 2), (2, 1)]+([] if opened else [(1, 0)])
        T = odds(tree) ^ ({0, 1} if opened else set())
        cases = [({3}, (3, 0)), ({2}, (1, 2))]
        if opened:
            cases.append(({0, 3}, (2, 1)))
        for S, expected in cases:
            assert len(S & T) % 2
            crossings = tuple(sum((i in S) != (j in S) for i, j in edges)
                              for edges in (tree, walk))
            assert crossings == expected and sum(crossings) == 3


# Directed tree construction, exact reference walks and supporting weights.
def search_tree(arcs):
    tree = set()
    seen = {0}
    for _ in range(len(arcs)):
        for i, j in sorted(arcs):
            if i in seen and j not in seen:
                seen.add(j)
                tree.add((i, j))
    return seen, tree


def oracle(cost, price, branches):
    nodes = sorted(price)
    if len(nodes) == 1:
        return set()
    c, p = cost.copy(), price.copy()
    for i in nodes[1:]:
        sub = min(p[i], min(c[j, i] for j in nodes if j != i))
        p[i] -= sub
        for j in nodes:
            if j != i:
                c[j, i] -= sub
    for v in nodes[1:]:
        if p[v] != 0:
            continue
        branches.add("delete")
        del p[v]
        reduced, expansion = {}, {}
        for i, j in permutations(p, 2):
            if c[i, j] <= c[i, v] + c[v, j]:
                reduced[i, j] = c[i, j]
                expansion[i, j] = {(i, j)}
            else:
                reduced[i, j] = c[i, v] + c[v, j]
                expansion[i, j] = {(i, v), (v, j)}
        rec = oracle(reduced, p, branches)
        arcs = set().union(*(expansion[e] for e in rec))
        return search_tree(arcs)[1]

    zeros = {e for e in c if c[e] == 0}
    seen, tree = search_tree(zeros)
    if len(seen) == len(nodes):
        branches.add("zero tree")
        return tree
    path = []
    v = min(set(nodes) - seen)
    while v not in path:
        path.append(v)
        v = min(i for i, j in zeros if j == v)
    cycle = path[path.index(v):]
    branches.add("contract")
    groups = {i: [i] for i in nodes if i not in cycle}
    groups[v] = cycle
    reduced, rep = {}, {}
    for i, j in permutations(groups, 2):
        e = min(product(groups[i], groups[j]), key=c.__getitem__)
        reduced[i, j], rep[i, j] = c[e], e
    rec = oracle(reduced, {i: sum(p[j] for j in g) for i, g in groups.items()},
                 branches)
    arcs = {rep[e] for e in rec}
    if any(j == v for i, j in rec):
        arcs.update(zip(cycle[1:] + cycle[:1], cycle))
        branches.add("expand")
    else:
        branches.add("absent")
    return search_tree(arcs)[1]


def best_walk(cost, price):
    # Exact walk optimum via metric closure and all ordered subsets.
    # Expand closure arcs for one direction and shortcut first visits for the other.
    d = cost.copy()
    for k in price:
        for i, j in permutations(price, 2):
            if k not in (i, j):
                d[i, j] = min(d[i, j], d[i, k] + d[k, j])
    clients = sorted(set(price) - {0})
    best = sum(price[i] for i in clients)
    for length in range(1, len(clients)+1):
        for path in permutations(clients, length):
            cost_walk = sum(d[i, j] for i, j in zip((0,)+path, path))
            missed = sum(price[i] for i in clients if i not in path)
            best = min(best, cost_walk + missed)
    return best


def check_oracle():
    branches = set()
    count = 0
    def check(c, p):
        tree = oracle(c, p, branches)
        seen, recovery = search_tree(tree)
        assert recovery == tree and len(tree) == len(seen) - 1
        value = sum(c[e] for e in tree) + sum(p[i] for i in p if i not in seen)
        assert value <= best_walk(c, p)
    arcs = list(permutations(range(3), 2))
    for costs in product((0, 1, 3), repeat=len(arcs)):
        c = dict(zip(arcs, costs))
        for a, b in product((0, 1, 4), repeat=2):
            check(c, {0: 0, 1: a, 2: b})
            count += 1
    # Additional deterministic cases with more levels of recursion.
    for k in range(1, 101):
        c = {(i, j): (i*i + 5*j + 3*i*j*k + k*k + k*i) % 13
             for i, j in permutations(range(5), 2)}
        p = {i: (13*i + k*i*i) % 16 for i in range(5)}
        check(c, p)
        count += 1
    assert branches == {"delete", "zero tree", "contract", "expand", "absent"}
    print("Directed tree versus walk instances", count)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def corners(vectors):
    """Vertices of the lower-envelope cells on a segment or triangle."""
    dim = len(vectors[0])
    unit = [tuple(int(i == j) for i in range(dim)) for j in range(dim)]
    ret = set()
    for v in vectors:
        rows = unit + [tuple(x-y for x, y in zip(w, v)) for w in vectors if w != v]
        for active in combinations(rows, dim-1):
            if dim == 2:
                (a, b), = active
                ray = (b, -a)
            else:
                (a, b, c), (d, e, f) = active
                ray = (b*f-c*e, c*d-a*f, a*e-b*d)
            if sum(ray) == 0:
                continue
            w = tuple(Q(x, sum(ray)) for x in ray)
            if all(dot(w, row) >= 0 for row in rows):
                ret.add(w)
    assert set(unit) <= ret
    return sorted(ret)


def list_test(d, root, groups, forced=None):
    """Run Lemma 2 and test its final supporting inequalities."""
    nodes = [root] + [i for i in range(len(d)) if i != root]
    def record(tree):
        present = frozenset([root] + [j for i, j in tree])
        assert forced is None or forced in present
        size = sum(d[i][j] for i, j in tree)
        vector = (size,) + tuple(len(g-present) for g in groups)
        return vector, (size, present, tuple(sorted(tree)))
    star = [(root, i) for i in nodes[1:]]
    pool = dict([record(star)])
    while True:
        weights = corners(list(pool))
        for w in weights:
            c = {(i, j): w[0]*d[nodes[i]][nodes[j]]
                 for i, j in permutations(range(len(d)), 2)}
            p = {i: sum(v for v, g in zip(w[1:], groups) if node in g)
                 for i, node in enumerate(nodes)}
            if forced is not None:
                p[nodes.index(forced)] += 1 + sum(c.values())
            tree = [(nodes[i], nodes[j]) for i, j in oracle(c, p, set())]
            key, item = record(tree)
            if dot(w, key) < min(dot(w, v) for v in pool):
                pool[key] = item
                break
        else:
            break
    # Compare the minimum over the computed list against every simple path.
    # A repeated visit can be shortcut here since d is a metric.
    paths = set()
    for k in range(len(d)):
        for order in permutations(nodes[1:], k):
            chosen = {root, *order}
            if forced is not None and forced not in chosen:
                continue
            l = sum(d[i][j] for i, j in zip([root]+list(order), order))
            paths.add((l,) + tuple(len(g-chosen) for g in groups))
    for w in weights:
        assert min(dot(w, v) for v in pool) <= min(dot(w, v) for v in paths)
    return list(pool.values())


def traversal(tree, root, end=None):
    """Walk the off-spine branches first at each vertex."""
    size, present, arcs = tree
    chain = {}
    v = root if end is None else end
    parents = {j: i for i, j in arcs}
    while v != root:
        chain[parents[v]] = v
        v = parents[v]
    def walk(i):
        result = [i]
        for a, b in arcs:
            if a == i and b != chain.get(i):
                result += walk(b) + [i]
        if i in chain:
            result += walk(chain[i])
        return result
    route = walk(root)
    assert frozenset(route) == present
    assert route[-1] == (root if end is None else end)
    return route


def small_metric(size, seed):
    rng = Random(seed)
    d = [[0]*size for _ in range(size)]
    for i, j in combinations(range(size), 2):
        d[i][j] = d[j][i] = rng.randint(1, 30)
    for k, i, j in product(range(size), repeat=3):
        d[i][j] = min(d[i][j], d[i][k]+d[k][j])
    return d


def subsets(nodes):
    for k in range(len(nodes)+1):
        yield from combinations(sorted(nodes), k)


def length(d, path):
    return sum(d[i][j] for i, j in zip(path, path[1:]))


def odds(arcs):
    s = set()
    for i, j in arcs:
        s.symmetric_difference_update((i, j))
    return frozenset(s)


def matching(d, T):
    # Tiny test instances use enumeration in place of the blossom algorithm.
    if not T:
        return 0, []
    i = min(T)
    candidates = []
    for j in sorted(T-{i}):
        value, pairs = matching(d, T-{i, j})
        candidates.append((value+d[i][j], pairs+[(i, j)]))
    return min(candidates)


def corrected(d, tree, x):
    b, nodes, arcs = tree
    terminals = odds(arcs) ^ {0} ^ {x}
    cost, edges = matching(d, terminals)
    assert odds(edges) == terminals
    unused = list(arcs)+edges
    stack, route = [0], []
    while stack:
        v = stack[-1]
        for i, (a, c) in enumerate(unused):
            if v in (a, c):
                stack.append(a if v == c else c)
                unused.pop(i)
                break
        else:
            route.append(stack.pop())
    route.reverse()
    assert route[0] == 0 and route[-1] == x and not unused
    assert set(route) == set(nodes) and length(d, route) == b+cost
    return route


def pack(d, arcs):
    return (sum(d[i][j] for i, j in arcs),
            frozenset([0]+[j for _, j in arcs]), tuple(arcs))


def optimum_subtrees(d, tree, x):
    # Key is cardinality, followed by the flag for containing x.
    def visit(i):
        tab = {(int(i != 0), i == x): (0, ())}
        for a, child in tree[2]:
            if a != i:
                continue
            childtab = visit(child)
            new = tab.copy()
            for (k, f), (cost, E) in tab.items():
                for (l, g), (price, F) in childtab.items():
                    key = (k+l, f or g)
                    choice = (cost+price+d[i][child], E+F+((i, child),))
                    if key not in new or choice < new[key]:
                        new[key] = choice
            tab = new
        return tab
    out = {}
    for (k, f), (cost, arcs) in visit(0).items():
        if f:
            out[k] = pack(d, arcs)
            assert x in out[k][1] and len(out[k][1]) == k+1 and cost == out[k][0]
    return out


def all_trees(d):
    for selected in subsets(range(1, len(d))):
        vertices = [0]+list(selected)
        for parents in product(vertices, repeat=len(selected)):
            arcs = list(zip(parents, selected))
            if set(vertices) == search_tree(arcs)[0]:
                yield pack(d, arcs)


def check_parity():
    d = small_metric(5, 438)
    tested = cuts = cores = savings = trees = 0
    for tree in all_trees(d):
        trees += 1
        b, nodes, arcs = tree
        closed = length(d, corrected(d, tree, 0))
        for x in nodes:
            tab = optimum_subtrees(d, tree, x)
            brute = {}
            for choice in subsets(arcs):
                seen = search_tree(choice)[0]
                if x in seen and len(seen) == len(choice)+1:
                    cost = sum(d[i][j] for i, j in choice)
                    brute[len(choice)] = min(brute.get(len(choice), cost), cost)
            assert brute == {k: t[0] for k, t in tab.items()}
            opened = length(d, corrected(d, tree, x))
            D = d[0][x]
            for group in subsets(nodes-{0, x}):
                for order in permutations(group):
                    walk = [0]+list(order)+[x]
                    s = max(1, length(d, walk))
                    parent = {j: i for i, j in arcs}
                    core = set()
                    for v in walk:
                        while v:
                            core.add((parent[v], v))
                            v = parent[v]
                    L = sum(d[i][j] for i, j in core)
                    assert tab[len(core)][0] <= L
                    xi = max(0, Q(s-L, s))
                    C, E = parity_gains(xi, Q(D, s))
                    assert closed <= 2*(b-s*C)
                    assert opened <= 2*b-D-2*s*E
                    savings += int(C > 0)+int(E > 0)
                    cores += 1
                    for is_open, actual in [(False, closed), (True, opened)]:
                        end = x if is_open else 0
                        T = odds(arcs) ^ {0} ^ {end}
                        p = walk if is_open else walk+[0]
                        triples = [(i, j, 1 if (i, j) in core else 3) for i, j in arcs]
                        triples += [(i, j, 1) for i, j in zip(p, p[1:]) if i != j]
                        assert 3*(actual-b) <= sum(d[i][j]*u for i, j, u in triples)
                        for ss in subsets(nodes-{0}):
                            S = set(ss)
                            if len(S & T) % 2:
                                cuts += 1
                                mass = sum(u for i, j, u in triples if (i in S) != (j in S))
                                assert mass >= 3
                        tested += 1
    assert trees == 1+4+6*3+4*16+125 and savings
    print("Rooted trees, core cases, parity modes, odd cuts, positive savings",
          trees, cores, tested, cuts, savings)


def graph_test(d):
    n = len(d)-1
    clients = frozenset(range(1, n+1))
    choices = [[] for _ in range(n+1)]
    tests = [0, 0, 0]
    def charge(path, waiting):
        due = set(waiting)
        val = 0
        for i, j in zip(path, path[1:]):
            due.discard(i)
            val += len(due)*d[i][j]
        due.discard(path[-1])
        return val, frozenset(due)
    def add(row, out, options, cost):
        for p in range(n+1):
            price = cost(p)
            assert price >= 0
            choices[p].append((out, options, price))
            # Size p suffices by monotonicity in the waiting set.
            for group in combinations(sorted(clients), p):
                a, b = (charge(path, group) for path in options)
                assert a[1] == b[1] and len(a[1]) <= out
                assert a[0]+b[0] <= 2*price
                tests[row] += 1
    cache = {}
    for x in range(n+1):
        for B in list_test(d, 0, [clients], x):
            miss = clients-B[1]
            U = len(miss)
            closed = corrected(d, B, 0)
            opened = corrected(d, B, x)
            lc, lo, D = length(d, closed), length(d, opened), d[0][x]
            add(0, U, (closed, closed[::-1]), lambda p: Q(lc*(p+U), 2))
            if (x, miss) not in cache:
                cache[x, miss] = list_test(d, 0, [clients, miss], x)
            for row, candidates in [(1, cache[x, miss]), (2, optimum_subtrees(d, B, x).values())]:
                for tree in candidates:
                    a, present, _ = tree
                    assert x in present
                    V, m = len(clients-present), len(miss & present)
                    earlier = traversal(tree, 0, x)
                    options = (earlier+opened[::-1], [0]+earlier[::-1]+opened+[0])
                    def cost(p):
                        Vp = min(p, V)
                        return Q((2*a-D)*(p+Vp)+lo*(Vp+U-m)+D*(p+U-m), 2)
                    add(row, U-m, options, cost)
    best = {n: (0, [])}
    for _ in range(n):
        new = best.copy()
        for p, (val, seq) in best.items():
            for out, options, price in choices[p]:
                if out not in new or val+price < new[out][0]:
                    new[out] = (val+price, seq+[(out, options)])
        best = new
    bound, witness = best[0]
    waiting = clients
    walk = [0]
    for out, options in witness:
        part = min(options, key=lambda path: charge(path, waiting)[0])
        _, waiting = charge(part, waiting)
        assert len(waiting) <= out
        walk += part
    order = list(dict.fromkeys(walk))
    actual = charge(order, clients)[0]
    opt = min(charge([0]+list(o), clients)[0] for o in permutations(clients))
    assert not waiting and set(order) == set(range(n+1))
    assert opt <= actual <= charge(walk, clients)[0] <= bound <= Q("3.48")*opt
    return tests, (opt, actual, bound)


def check_algorithm():
    totals = [0]*3
    ratios = []
    for size, seed in [(2, 1), (4, 117), (5, 27), (5, 439), (6, 11)]:
        tests, values = graph_test(small_metric(size, seed))
        totals = [a+b for a, b in zip(totals, tests)]
        ratios.append("/".join(map(str, values)))
    print("Graph checks for closed, two-count pair and subtree pair", *totals)
    print("Small metrics OPT / constructed / graph bound", *ratios)


def check_scaling():
    """Compare all orders before and after ceiling the distances on small lines."""
    tests = changed = 0
    for positions in [(0, 17), (0, 1, 7, 11, 19), (0, -2, 13, 17, 10**9+7)]:
        n = len(positions)-1
        D0 = max(map(abs, positions))
        sigma = epsilon*D0/(n*n)
        d = [[abs(i-j) for j in positions] for i in positions]
        scaled = [[-((-x)//sigma) for x in row] for row in d]
        for i, j, k in product(range(n+1), repeat=3):
            assert scaled[i][j] <= min(2*n*n/epsilon, scaled[i][k]+scaled[k][j])
        for order in permutations(range(1, n+1)):
            def latency(metric):
                legs = zip((0,)+order, order)
                return sum((n-i)*metric[a][b] for i, (a, b) in enumerate(legs))
            loss = sigma*latency(scaled)-latency(d)
            assert 0 <= loss <= sigma*n*(n+1)/2 <= epsilon*D0
            changed += int(loss > 0)
            tests += 1
    assert 0 < changed < tests
    print("Scaling checks and orders with positive rounding loss", tests, changed)


def check_star():
    """The six-client example for reciprocal weighting."""
    radii = [0, 1, 1, 1, 1, 5, 6]
    d = [[0 if i == j else a+b for j, b in enumerate(radii)]
         for i, a in enumerate(radii)]
    clients = set(range(1, 7))
    arrivals = [length(d, list(range(i+1))) for i in range(1, 7)]
    assert arrivals == [1, 3, 5, 7, 13, 24]
    later = list_test(d, 0, [clients], 3)
    assert {4, 15} <= {b for b, _, _ in later}
    miss = {5, 6}
    earlier = list_test(d, 0, [clients, miss], 3)
    atoms = [(a, len(clients-nodes), len(nodes & miss))
             for a, nodes, _ in earlier if a in (4, 6)]
    assert sorted(atoms) == [(4, 2, 0), (6, 4, 1)]
    p, s, v = 5, 5, 3
    plain = sum(Q(a*(p+V), 2) for a, V, _ in atoms)
    tilted = sum(a for a, _, _ in atoms)/sum(Q(1, p+V) for _, V, _ in atoms)
    assert tilted == Q(315, 8) < s*(p+v) < plain == 41
    print("Star example, original and reweighted means", plain, tilted)


def predecessor_law(rng, n, v, U, M, s, D):
    """Unordered length/count moments, sometimes with positive covariance."""
    inc = rng.randint(0, min(v, n-v))
    k = n-v
    lower = max(0, k+inc-(n-U), 2*M-min(U, k-inc))
    upper = min(U, k+inc, 2*M-max(0, k-inc-(n-U)))
    if lower > upper:
        inc, lower, upper = 0, M, M
    m = rng.randint(lower, upper)
    bump = (s-D)*rng.choice([Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1)])
    law = [(s+bump, v-inc, m), (s-bump, v+inc, 2*M-m)]
    for a, V, hits in law:
        assert a >= D and 0 <= hits <= U and 0 <= n-V-hits <= n-U
    return law


def synthetic_phase(rng, n, p0, v, u, t, counters):
    # s and t have arbitrary scale. Keep the same B law for both comparisons.
    s, h = t/q, q*t
    D = s*rng.choice([Q(0), Q(1, 5), Q(1, 3), Q(1, 2), Q(1)])
    split = rng.choice([1, 1, 2, 5, 12])
    spare = rng.choice([Q(0), Q(1, 2), Q(3, 4), Q(1)])*(t-D)
    spread = rng.randint(0, min(n-u, u//split))
    pairs = []
    short_skip = v > 0 and p0 < cutoff*v
    counters["skip pair"] += int(short_skip)
    for prob, b, U in [(Q(split, split+1), t-spare, u+spread),
                        (Q(1, split+1), t+split*spare, u-split*spread)]:
        L = min(b, max(D, s*rng.choice([0, Q(1, 3), Q(1, 2), Q(4, 5), 1, 2])))
        M = rng.randint(max(0, U-v), min(U, n-v))
        earlier = predecessor_law(rng, n, v, U, M, s, D)
        counters["positive covariance"] += int((earlier[0][0]-s)*(earlier[0][1]-v) > 0)
        counters["misses"] += int(M > 0)
        counters["excess"] += int(U > v)
        counters["large b"] += int(b >= 4*t)
        # Use the unreduced formulas in Lemma 4, then weaken to (3).
        xi = max(0, 1-L/s)
        C, E = parity_gains(xi, D/s)
        closed2 = min(2*b, 2*b-(2*L-s-D)/3)
        open2 = min(2*b-D, 2*b-(2*L-s)/3)
        assert closed2 <= 2*(b-s*C) and open2 <= 2*b-D-2*s*E
        assert open2 >= D and closed2 >= 0
        r = min(Q(U, v), Q(1)) if v else Q(0)
        j = omission(r)
        counters["positive omission"] += int(j > 0)
        assert 0 <= j <= delta
        Y = C*(1+r) + Aquad/z*max(0, r-rho)**2
        if short_skip:
            H = Q(3, 5)
        elif v:
            H = D/s+(1+r)*E+theta(b/s)*(Q(p0, v)+1)*xi
        else:
            H = 0
        if v:
            price = 0 if short_skip else mu*r*(1-b/t)
            assert z*Y+w*H >= alpha+beta*r+price
        pairs.append((prob, U, b, j, closed2, open2, H, Y, r, L, earlier, E, M))
    assert sum(row[0]*row[2] for row in pairs) == t
    assert sum(row[0]*row[1] for row in pairs) == u
    assert sum(row[0]*row[2]*row[8] for row in pairs) <= t*sum(row[0]*row[8] for row in pairs)
    gain1 = s*v*sum(row[0]*row[7] for row in pairs)
    gain1 += delta*(h/2+t-s/6)*(u-v*sum(row[0]*row[8] for row in pairs))
    gain2 = s*v*sum(row[0]*row[6] for row in pairs)
    assert z*gain1+w*gain2 >= s*(alpha*v+beta*u)
    return (p0, v, u, t, D, pairs, gain1, gain2, short_skip)


def simulate_singles(phases, counters):
    y = phases[0][1]
    cost = budget = Q(0)
    for _, v, u, t, D, law, gain1, _, _ in phases:
        following = Q(0)
        slope = baseline = raw = Q(0)
        for pr, U, b, j, lc, lo, H, Y, r, L, alaw, E, M in law:
            raw += pr*(1-j)*lc*(y+U)/2
            following += pr*((1-j)*U+j*y)
            C, _ = parity_gains(max(0, 1-L*q/t), D*q/t)
            slope += pr*(1-j)*(b-t/q*C)
            baseline += pr*(1-j)*(t-t/q*C)*(v+U)
        assert raw <= baseline+max(slope, t/2)*(y-v)
        counters["positive carry"] += int(y > v)
        counters["negative carry"] += int(y < v)
        cost += raw
        budget += t*(v+u)-gain1
        y = following
    assert y == 0 and cost <= budget


def simulate_pairs(phases, parity, counters):
    incoming = {phases[parity][0]: Q(1)}
    cost = budget = Q(0)
    for p0, v, u, t, D, law, _, gain2, skip in phases[parity::2]:
        s, h = t/q, t*q
        nxt = defaultdict(Q)
        assert sum(p*pr for p, pr in incoming.items()) <= p0
        for p, pp in incoming.items():
            conditional = slope = Q(0)
            for pr, U, b, j, lc, lo, H, Y, r, L, alaw, E, M in law:
                th = theta(b/s)
                xi = max(0, 1-L/s)
                if skip:
                    raw, out = lc*(p+U)/2, U
                    slope += pr*t
                else:
                    slope += pr*s*(1-th*xi) if v else pr*s
                    def trial(a, V, m):
                        Vp = min(V, p)
                        # Graph charge, before the transformations in Section 6.
                        row = ((2*a-D)*(p+Vp)+lo*(Vp+U-m)+D*(p+U-m))/2
                        return (row+h/2*(U-m), row, U-m)
                    outcomes = [trial(*a) for a in alaw]
                    c = b-s*E
                    ref = s*(p+v)+(c-D)*v+(c+h/2)*U
                    assert min(outcomes)[0] <= ref-(c+h/2)*M/2
                    if L < s:
                        sub = trial(L, v+M, 0)
                        assert sub[0] <= ref-(s-L)*(p+v)+(L+c-D)*M
                        assert th*(L+c-D) <= (1-th)*(c+h/2)/2
                        counters["subtree better"] += int(sub[0] < min(outcomes)[0])
                        outcomes.append(sub)
                    best, raw, out = min(outcomes)
                    assert best <= ref-s*th*xi*(p+v)
                nxt[out] += pp*pr
                cost += pp*pr*raw
                conditional += pr*(raw+h/2*out)
            # At v=0 the proof uses (9) alone.
            assert slope >= s/2
            assert conditional <= s*(p0+v)+t*(v+u)+h/2*u-gain2+slope*(p-p0)
        assert sum(nxt.values()) == 1
        incoming = nxt
        budget += s*(p0+v)+t*(v+u)-gain2
    assert incoming[0] == 1 and cost <= budget


def check_sequences():
    rng = Random(348017)
    counters = defaultdict(int)
    windows = 112
    for _ in range(windows):
        n = rng.randint(28, 250)
        tail = sorted((rng.randint(1, n-1) for _ in range(rng.randint(5, 14))),
                      reverse=True)
        counts = [n]*4+tail+[0]*5
        phases = [synthetic_phase(rng, n, counts[i-2], counts[i-1], counts[i],
                                  q**(i-3), counters) for i in range(2, len(counts))]
        simulate_singles(phases, counters)
        for parity in (0, 1):
            simulate_pairs(phases, parity, counters)
    assert min(counters.values()) > 0
    print("Synthetic windows, each with closed singles and both pair parities", windows)
    print("Stress coverage", dict(counters))


def check_affine():
    """Test (13)-(16) with slack in both moment bounds, including low slopes."""
    s, t, h = Q(1), q, q*q
    low = high = tests = 0
    for v, u in [(1, 1), (5, 4), (8, 7), (11, 11)]:
        for prob, U0, U1 in product((Q(1, 5), Q(1, 2), Q(4, 5)),
                                    (0, 1, 2, 5), (2, 5, 7, 8, 9, 14)):
            avg = prob*U0+(1-prob)*U1
            if U0 > U1 or avg > u:
                continue
            for b0, b1 in [(s, s), (t, s), (2*t, s), (t, t), (s/3, s/4)]:
                if prob*b0+(1-prob)*b1 > t:
                    continue
                for C0, C1 in product((Q(0), Q(1, 6)), repeat=2):
                    law = [(prob, U0, b0, C0), (1-prob, U1, b1, C1)]
                    def mean(fn):
                        return sum(pr*fn(U, b, C, min(Q(U, v), 1),
                                         omission(min(Q(U, v), 1)))
                                   for pr, U, b, C in law)
                    slope = mean(lambda U, b, C, R, j: (1-j)*(b-s*C))
                    base = mean(lambda U, b, C, R, j: (1-j)*(t-s*C)*(v+U))
                    safe = max(slope, t/2)
                    assert t/2 <= safe <= t
                    low += int(slope < t/2)
                    high += int(slope >= t/2)
                    for incoming in [Q(0), Q(v, 2), Q(v), Q(v*4)]:
                        raw = mean(lambda U, b, C, R, j: (1-j)*(b-s*C)*(incoming+U))
                        assert raw <= base+safe*(incoming-v)
                        tests += 1
                    spill = mean(lambda U, b, C, R, j: j*(v-U))+avg-u
                    gain = s*v*mean(lambda U, b, C, R, j:
                                    (1+R)*C + Aquad/z*max(0, R-rho)**2)
                    excess = u-v*mean(lambda U, b, C, R, j: R)
                    gain += delta*(h/2+t-s/6)*excess
                    for F in [h/2, h/(1-q*delta)]:
                        assert t*(v+u)-base-F*spill >= gain
    assert high and low
    print("Affine charge tests, low and high slope laws", tests, low, high)


if __name__ == "__main__":
    arithmetic()
    check_scaling()
    check_oracle()
    check_parity()
    check_algorithm()
    check_star()
    check_sequences()
    check_affine()
    print("All checks passed.")
