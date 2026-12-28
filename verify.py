#!/usr/bin/env python3
"""Weighted metric minimum latency. Exact certificates and finite tests.

Run with Python 3.9 or later and assertions enabled. Only the standard
library is needed. Equation numbers refer to the accompanying article.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import ceil, factorial
from random import Random

if not __debug__:
    raise RuntimeError("This verifier requires assertions")

eps = Q(1, 10**7)
q = Q(69, 20)
G = Q(".154620")
one = Q(1)
zero = Q(0)
half = Q(1, 2)
sixth = Q(1, 6)
alpha = Q(2, 3)
gates = list(map(Q, ["0", ".06", ".17", "1"]))
prob = list(map(Q, [".171930", ".182000", ".242105"]))
height = list(map(Q, ["-.040003", "-.029934", "-.016612"]))


def upper(x, places=12):
    k = 10**places
    a = ceil(x*k)
    assert Q(a-1, k) < x <= Q(a, k)
    return f"{a//k}.{a%k:0{places}d}"


def log_bounds(x, n=32):
    z = (x-1)/(x+1)
    assert isinstance(z, Q) and 0 <= z < 1
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return lo, lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))


def row(dstar, xi, opened):
    d = dstar if opened else zero
    m = (3 if opened else 1)*dstar
    c = max(0, 1-m)*sixth
    C = max(0, 1-m-2*xi)*sixth
    assert 0 <= c-C <= min(c, xi/3) and d+3*c <= 1
    return d, c, C


def schedule():
    vals = []
    for l, j in product(range(3), repeat=2):
        assert 1-2*max(prob) > 0 and 2*min(prob) > Q(1, 3)
        for R, d in product(gates[j:j+2], [zero, Q(1, 3), one]):
            closed = (1+R)*(1-d)/6
            opened = d+(1+R)*max(1-3*d, 0)/6
            value = (1-prob[l]-prob[j])*closed + prob[l]*opened
            vals.append(value-height[l]+q*R*height[j])
    assert len(vals) == 54 and min(vals) == Q(".1546216") > G
    print("Schedule vertices", len(vals), "minimum", min(vals))
    # Integrate the rotation rule exactly over the cells of lambda.
    points = sorted({zero, one} | {(-Q(j, 3)) % 1 for j in range(3)} |
                    {(2*p-Q(j, 3)) % 1 for p in prob for j in range(3)})
    for rows in product(range(3), repeat=3):
        mass = [zero]*3
        for a, b in zip(points, points[1:]):
            for sample in [a, (a+b)/2]:
                flags = [((sample+Q(k, 3)) % 1 < 2*prob[r]) for k, r in enumerate(rows)]
                assert any(flags)
            for i in range(3):
                mass[i] += flags[i]*(b-a)/2
        assert mass == [prob[i] for i in rows]
    # Numerical constants of Sections 3 and 5.
    assert 1-1/(1+4*eps) >= 2*eps
    assert 1/(6*q) < Q(1, 20) and 1/q < Q(3, 10)
    assert 2-Q(7, 20)-3*sixth > 1
    assert Q(3, 10)+sixth < half and 2*sixth < half
    assert alpha+alpha**2*2/4 == Q(8, 9) < 1
    # 6B(B-1/6)-(5B+3)(B-1/2)=(B-3/4)^2+15/16.
    # Coefficients in ascending powers, after clearing denominators.
    assert (3*half, -one-3+5*half, 6-5) == (Q(9, 16)+Q(15, 16), -2*Q(3, 4), 1)
    lo, hi = log_bounds(q)
    assert hi-lo < Q(1, 10**16)
    numerator = (1+4*eps)*(1+3*eps)*(1+q-G)
    assert Q("3.468566204860") < numerator/hi <= numerator/lo
    assert numerator/lo < Q("3.468566204861") < Q("3.46857")
    print("Six-tree ceiling including both inflations", upper(numerator/lo))


def refined_schedule():
    """Piecewise-linear matching certificate, using only exact fractions."""
    from bisect import bisect_right
    knots = [Q(x, 100) for x in (0, 4, 8, 15, 18, 20, 24, 28, 75, 100)]
    vals = [Q(x, 10**5) for x in (1233, 2569, 3714, 5654, 6463,
                                  6925, 7408, 7914, 14712, 18233)]
    slopes = [(b-a)/(v-u) for a, b, u, v in zip(vals, vals[1:], knots, knots[1:])]
    slopes.append(zero)
    intercept = [h-x*m for h, x, m in zip(vals, knots, slopes)]
    assert min(slopes) >= 0 and max(slopes) <= 1 and min(intercept) >= 0
    def phi(x):
        assert x >= 0
        j = bisect_right(knots, x)-1
        return slopes[j]*x+intercept[j]
    assert all(phi(x) == y for x, y in zip(knots, vals))
    cut, loss, GM = Q(".63"), Q(".06"), Q(".15547")
    step_count = 5000
    tests = 0
    low = one
    for i in range(1, step_count+1):
        R = Q(i, step_count)
        k = q*R
        a = (1+R)/6
        zc = (1-2*a)/3
        assert 0 < zc < 1 and zc <= (1-2*a)**2
        # For fixed R, the minimum over z is attained at an endpoint,
        # a knot of phi, the switch zc, or a preimage of a knot of phi.
        m1, m2 = a/(1-2*a), a/(1+a)
        assert a-m1*zc == m2*(1-zc)
        check = set(knots)
        check.add(zc)
        for x in knots:
            z1 = (a-k*x)/m1
            z2 = 1-k*x/m2
            if 0 <= z1 <= zc:
                check.add(z1)
            if zc <= z2 <= 1:
                check.add(z2)
        extra = loss*max(0, R-cut)
        for z in check:
            t = max(a-m1*z, m2*(1-z))
            assert 0 <= t <= a
            val = t+phi(z)-k*phi(t/k)+extra
            low = min(val, low)
            tests += 1
    assert tests == 73697 and low == Q(47657457213, 306440000000) > Q(".155519")
    assert Q(".155519")-(sixth+loss)/step_count > GM
    print("Matching breakpoints", tests, "minimum", low)
    # Nonoverlapping omissions, selective mixing, and bounded blocks.
    drop = lambda R: q*(1+R)-q*q*(1-R)-(1+R)/6-q*R/3
    assert drop(cut) == Q(26809, 120000) > 0
    gain = (drop(one)-drop(zero))*(1-3*max(prob))/2
    assert gain == Q(921935291, 480000000) > Q("1.9")
    assert 60*min(prob)/10 > 1 and Q(".9")+2*max(prob)/10 < 1
    assert Q(".04")*Q("1.9") > Q(".96")*Q(".9")*loss
    G2 = Q(".96")*(Q(".9")*GM+Q(".1")*G)+Q(".04")*G
    assert G2 == Q(".1553544")
    lo, hi = log_bounds(q)
    numerator = (1+4*eps)*(1+3*eps)*(1+q-G2)
    assert Q("3.467973168849") < numerator/hi <= numerator/lo
    assert numerator/lo < Q("3.467973168850") < Q("3.467974")
    assert Q("3.467974")-Q("3.46733526") < Q(".000639")
    print("Sixty-tree ceiling including both inflations", upper(numerator/lo))


def test_tilings():
    """Independent finite-window checks of the DP, interval rounding and deletions."""
    rng = Random(16859)
    intervals = removed = runs = 0
    for _ in range(24):
        size = 84
        ratios = [Q(rng.choice([0, 1, 2, 4, 6, 8, 10, 12, 13, 17, 20, 20]), 20)
                  or Q(1, 1000) for _ in range(size-1)]+[zero]
        dist = [Q(rng.randint(0, 30), 30) for _ in ratios]
        a, u, times = [one], [one], [one]
        for R in ratios:
            a.append(q*R*a[-1])
            times.append(q*times[-1])
            u.append(u[-1]*R)
        bins = [next(i for i, hi in enumerate(gates[1:]) if R <= hi) for R in ratios]
        C = [v*(1+R)*(1-d)/6 for v, R, d in zip(a, ratios, dist)]
        O = [v*(d+(1+R)*max(0, 1-3*d)/6) for v, R, d in zip(a, ratios, dist)]
        dp = [(zero, set()), (C[0], set())]
        for i in range(1, size):
            value, chosen = dp[-1]
            prev, old = dp[-2]
            best = (value+C[i], chosen) if value+C[i] > prev+O[i] else (prev+O[i], old|{i})
            dp.append(best)
        opt, M = dp[-1]
        assert opt >= Q(".15547")*sum(a[1:-1])-Q(".06")*sum(
            aa*max(R-Q(".63"), 0) for aa, R in zip(a[1:], ratios[1:]))-Q(".18233")*a[1]
        probs = [(9*int(i in M)+prob[bins[i-1]])/10 for i in range(size)]
        edges = [zero]
        for p in probs:
            edges.append(edges[-1]+p)
        cells = sorted({zero, one} | {x % 1 for x in edges})
        masses = [zero]*size
        for l, h in zip(cells, cells[1:]):
            mid = (l+h)/2
            selection = [i for i in range(size)
                         if ceil(edges[i]-mid) < edges[i+1]-mid]
            assert selection[0] < 60 and selection[-1] >= size-60
            assert all(2 <= j-i <= 60 for i, j in zip(selection, selection[1:]))
            for i in selection:
                masses[i] += h-l
            intervals += 1
        assert probs == masses
        assert sum(v*(int(i in M)) for i, v in enumerate(O))+sum(
            v for i, v in enumerate(C) if i not in M and i+1 not in M) == opt
        # Realize the short schedule and delete only interior unpaired positions.
        for parity, skip in product(range(2), repeat=2):
            seed = Q(rng.randrange(1000), 1000)
            T = {i for i in range(parity, size, 2)
                 if (seed+Q(i//2, 3)) % 1 < 2*prob[bins[i-1]]}
            assert all(2 <= j-i <= 6 for i, j in zip(sorted(T), sorted(T)[1:]))
            singles = {i for i in range(1, size-1) if i not in T and i+1 not in T}
            drop = {i for i in range(1, size-2) if i % 2 == skip and ratios[i] > Q(".63")
                    and i in singles and i+1 in singles}
            assert all(not ({i, i+1, i+2} & T) for i in drop)
            for i in drop:
                old = (times[i+1]*(u[i]+u[i+1])+times[i+2]*(u[i+1]+u[i+2])
                       -C[i]-C[i+1])
                new = times[i+2]*(u[i]+u[i+2])
                R = ratios[i]
                assert old-new >= a[i]*(q*(1+R)-q*q*(1-R)-(1+R)/6-q*R/3) > 0
            removed += len(drop)
            runs += 1
    assert removed > 0
    print("Tiling windows, interval cells, deletion schedules, deletions", 24, intervals, runs, removed)


def minimum_interval(R, g):
    """Enclose min_{x>1} f_g(x)-R log x, using a dyadic critical-point bracket."""
    def poly(x):
        return x*x-R*x+g
    a, b = one, Q(5)
    assert poly(a) < 0 < poly(b)
    for _ in range(52):
        mid = (a+b)/2
        if poly(mid) < 0:
            a = mid
        else:
            b = mid
    assert poly(a) <= 0 <= poly(b)
    # f_g increases. Bound log independently.
    low = 1+a-g*(1+1/a)-R*log_bounds(b)[1]
    high = 1+b-g*(1+1/b)-R*log_bounds(a)[0]
    assert low <= high and high-low < Q(1, 10**12)
    return low, high


def signs(d, R):
    def sign(pair):
        low, high = pair
        assert low > 0 or high < 0
        return 1 if low > 0 else -1
    closed = minimum_interval(R, (1-d)/6)
    first = minimum_interval(R, zero)
    last = minimum_interval(R, max(1-3*d, 0)*sixth)
    return sign(closed), sign(tuple(u+v-d for u, v in zip(first, last)))


def obstruction():
    assert minimum_interval(Q(3), sixth)[0] > 0
    assert minimum_interval(Q(3), zero)[0] > half
    assert minimum_interval(Q(4), zero)[1] < 0
    d0, d1 = map(Q, [".27389433", ".27389434"])
    lo, mid, hi = map(Q, ["3.46733526", "3.46733527", "3.46733528"])
    assert signs(d0, mid) == (-1, 1) and signs(d1, mid) == (1, -1)
    for d in [d0, d1]:
        assert signs(d, lo) == (1, 1) and signs(d, hi) == (-1, -1)
    assert signs(zero, Q("3.41907"))[0] > 0
    assert signs(zero, Q("3.41908"))[0] < 0
    assert Q("3.468566204861")-lo < Q(".001232")
    print(f"Constant-radial obstruction in ({upper(lo, 8)}, {upper(hi, 8)})")
    # Test all the prescribed odd cuts in the four-vertex example.
    tree = [(3, 0), (3, 1), (3, 2)]
    for opened in [False, True]:
        walk = [(0, 2), (2, 1)] + ([] if opened else [(1, 0)])
        terminals = odds(tree) ^ ({0, 1} if opened else set())
        cases = [({3}, (3, 0)), ({2}, (1, 2))]
        if opened:
            cases.append(({0, 3}, (2, 1)))
        for S, expected in cases:
            assert len(S & terminals) % 2 == 1
            assert tuple(sum((a in S) != (b in S) for a, b in E)
                         for E in [tree, walk]) == expected
    # Verify weighted metrics and the normalized integer-copy construction.
    for n, d in product([3, 4, 8, 15], [zero, d0, Q(1, 3), one]):
        weights = [Q(1, min(i, n)*(min(i, n)+1)) for i in range(1, 2*n+1)]
        assert sum(weights) == 1 and weights == sorted(weights, reverse=True)
        rad = [zero]+[max(1, d*i) for i in range(1, 2*n+1)]
        dist = [[min(abs(i-j), x+y) if i*j else x+y
                 for j, y in enumerate(rad)] for i, x in enumerate(rad)]
        assert all(dist[i][j] <= dist[i][k]+dist[k][j]
                   for i, j, k in product(range(2*n+1), repeat=3))
        assert all(dist[i-1][i] == 1 for i in range(1, 2*n+1))
        harmonic = sum(Q(1, i) for i in range(1, n+1))
        assert sum(i*w for i, w in enumerate(weights, 1)) == harmonic+half
        for k in range(n):
            assert sum(weights[k:]) == Q(1, k+1)
            assert abs(rad[k]-d*k) <= 1
        W = factorial(n+1)
        tau = Q(1, 10*W**3)
        copies = [int(W*w) for w in weights]
        assert sum(copies) == W and min(copies) >= 1 and W*W*tau < 1
        t = latency = zero
        for k, m in enumerate(copies, 1):
            t += 1
            assert k <= t <= k+W*tau
            latency += m*t+tau*m*(m-1)/2
            t += (m-1)*tau
        assert 0 < latency-W*(harmonic+half) < 1
    print("Harmonic metric families checked", 16)


# Directed walk comparison and small-instance tests.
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


def all_trees(d):
    for selected in subsets(range(1, len(d))):
        vertices = [0]+list(selected)
        for parents in product(vertices, repeat=len(selected)):
            arcs = list(zip(parents, selected))
            if set(vertices) == search_tree(arcs)[0]:
                yield pack(d, arcs)


def weight(w, S):
    return sum((w[i] for i in S), zero)


def scaled_pool(d, w, R, H, forced, S, test_all=True):
    """One guess, with both scales local. Trees are returned in actual units."""
    n = len(d)-1
    clients = frozenset(range(1, n+1))
    nodes = [i for i in range(n+1) if d[0][i] <= R]
    forced = set(forced) | {i for i in clients if w[i] > H}
    assert forced <= set(nodes)
    groups = [clients] + ([] if S is None else [S])
    length_unit, count_unit = eps*R/n, eps*H/n
    distances = {(i, j): ceil(d[nodes[i]][nodes[j]]/length_unit)
                 for i, j in permutations(range(len(nodes)), 2)}
    counts = {i: (ceil(w[i]/count_unit) if 0 < w[i] <= H else 0) for i in clients}
    assert max(distances.values(), default=0) <= 2*n/eps+1
    assert max(counts.values()) <= n/eps+1
    def vector(present, L):
        return (L,)+tuple(sum(counts[i] for i in g-present) for g in groups)
    def record(arcs):
        pts = {0} | {nodes[i] for _, i in arcs}
        assert forced <= pts
        return vector(pts, sum(distances[e] for e in arcs)), pack(
            d, [(nodes[i], nodes[j]) for i, j in sorted(arcs)])
    pool = dict([record([(0, i) for i in range(1, len(nodes))])])
    while True:
        normals = corners(list(pool))
        for ray in normals:
            cost = {e: ray[0]*c for e, c in distances.items()}
            price = {i: sum(x*counts[k] for g, x in zip(groups, ray[1:]) if k in g)
                     for i, k in enumerate(nodes)}
            for k in forced:
                price[nodes.index(k)] += 1+sum(cost.values())
            key, item = record(oracle(cost, price, set()))
            if dot(ray, key) < min(dot(ray, v) for v in pool):
                pool[key] = item
                break
        else:
            break
    if test_all:
        for subset in subsets(nodes[1:]):
            pts = frozenset((0,)+subset)
            if not forced <= pts:
                continue
            for order in permutations(subset):
                path = (0,)+order
                L = sum(distances[nodes.index(i), nodes.index(j)]
                        for i, j in zip(path, order))
                pathvec = vector(pts, L)
                for ray in normals:
                    assert min(dot(ray, t) for t in pool) <= dot(ray, pathvec)
                if R == max(d[0][i] for i in pts) and H == max(
                        (w[i] for i in clients-pts), default=0):
                    assert L*length_unit <= (1+eps)*length(d, path)
                    v0 = weight(w, clients-pts)
                    for g, val in zip(groups, pathvec[1:]):
                        missed = weight(w, g-pts)
                        assert missed <= val*count_unit <= missed+eps*v0
    return list(pool.values())


def scaled_subtrees(d, w, tree, forced):
    """Rooted subtree knapsack, using sparse integer length indices."""
    n = len(d)-1
    arcs = tree[2]
    desc = {}
    def descendants(i):
        desc[i] = {i}
        for a, j in arcs:
            if i == a:
                desc[i].update(descendants(j))
        return desc[i]
    assert descendants(0) == tree[1]
    assert forced <= tree[1]
    result = []
    for limit in {d[a][j] for a, j in arcs} | {0}:
        scale = eps*limit/n
        def visit(i):
            tab = {0: (w[i], ())}
            for a, j in arcs:
                if a != i:
                    continue
                new = tab.copy() if desc[j].isdisjoint(forced) else {}
                if d[a][j] <= limit:
                    children = visit(j)
                    index = ceil(d[a][j]/scale)
                    for L, (v, E) in tab.items():
                        for M, (u, F) in children.items():
                            k = L+M+index
                            val = (v+u, E+F+((a, j),))
                            if k not in new or val > new[k]:
                                new[k] = val
                tab = new
            return tab
        for k, (mass, path) in visit(0).items():
            item = pack(d, path)
            assert item[0] <= k*scale
            assert forced <= item[1] and mass == weight(w, item[1])
            result.append(item)
    return result


def check_local():
    runs = 0
    for seed, w in [(26, [zero, one, Q(2, 7), Q(7, 9), Q(5, 4)]),
                    (119, [zero, Q(10**30), Q(1, 10**40), Q(4), Q(2, 3)])]:
        d = small_metric(len(w), seed)
        if seed == 119:
            for i in range(4):
                d[i][4] = d[4][i] = 10**48
        for chosen in subsets(range(1, 5)):
            P = {0, *chosen}
            R = max(d[0][i] for i in P)
            H = max((w[i] for i in range(1, 5) if i not in P), default=0)
            for S in [None, {1, 3}, {2, 3, 4}]:
                forced = frozenset(chosen[::2])
                trees = scaled_pool(d, w, R, H, forced, S)
                assert all(forced <= tree[1] for tree in trees)
                runs += 1
    print("Local scale and supporting-plane tests", runs)


def check_parity():
    d = small_metric(5, 438)
    w = [zero, Q(7, 6), Q(1, 10**18), Q(10**11), Q(3, 10)]
    tested = cuts = cores = savings = trees = knapsacks = 0
    for tree in all_trees(d):
        trees += 1
        b, nodes, arcs = tree
        closed = length(d, corrected(d, tree, 0))
        for x in nodes:
            tab = scaled_subtrees(d, w, tree, {x})
            for choice in subsets(arcs):
                seen = search_tree(choice)[0]
                if x in seen and len(seen) == len(choice)+1:
                    L = sum(d[i][j] for i, j in choice)
                    assert any(a <= (1+eps)*L and weight(w, pts) >= weight(w, seen)
                               for a, pts, _ in tab)
                    knapsacks += 1
            opened = length(d, corrected(d, tree, x))
            D = d[0][x]
            for group in subsets(nodes-{0, x}):
                for order in permutations(group):
                    walk = [0]+list(order)+[x]
                    s = max(1, length(d, walk))*(1+4*eps)
                    parent = {j: i for i, j in arcs}
                    core = set()
                    for v in walk:
                        while v:
                            core.add((parent[v], v))
                            v = parent[v]
                    L = sum(d[i][j] for i, j in core)
                    xi = max(zero, 1-(1+eps)*L/s)
                    assert 2*L-s/(1+4*eps) >= s*(1-2*xi)
                    cores += 1
                    for is_open, actual in [(False, closed), (True, opened)]:
                        rad, c, C = row(D/s, xi, is_open)
                        assert actual <= 2*(b-s*C)-rad*s
                        assert b/s-C >= rad
                        savings += int(C > 0)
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
    print("Trees, knapsacks, shared cores, parity modes, odd cuts, savings",
          trees, knapsacks, cores, tested, cuts, savings)
def test_moments():
    """Stress (7) and the conditional estimates, including their exit branches."""
    rng = Random(3470567)
    stats = Counter()
    for _ in range(3600):
        v = Q(rng.randint(1, 200))
        u = v*rng.randint(0, 20)/20
        split = rng.randint(1, 9)
        lam = Q(split, split+1)
        swing = rng.randint(0, 10)*u/10
        U2, U1 = u-swing, u+split*swing
        # Probability lam on large b, small U.
        b1 = q*Q(rng.choice([0, 0, 1, 15, 33, 80]), 80)
        b2 = (q-(1-lam)*b1)/lam
        c = Q(rng.randint(1, 6), 36)
        def adjusted(b, U):
            return b*(v+U)+max(0, c-b)*max(0, U-v)
        val = lam*adjusted(b2, U2)+(1-lam)*adjusted(b1, U1)
        assert val <= q*(v+u)
        stats["positive error (7)"] += int(c > b1 and U1 > v)
    for _ in range(6800):
        opened = rng.choice([False, True])
        if opened:
            delta = r = zero
        else:
            d0 = rng.choice([one, zero, Q(1, 3), Q(2, 3)])
            dprev, cprev, _ = row(d0, zero, rng.choice([False, True]))
            delta, r = dprev/q, cprev/q
        dstar = Q(rng.choice([0, 0, 1, 2, 3, 5, 6, 9, 15, 30]), 30)
        v0 = Q(rng.randint(0, 20))
        e, v = eps*v0, (1+3*eps)*v0
        p = v*rng.choice([1, Q(11, 10), 2, q, 7, 15])+rng.randint(0, 2)
        U = rng.choice([v, zero, Q(rng.randint(0, 35)), v/3, v/6, 100*v])
        L = max(dstar, Q(rng.randint(0, 15), 12))
        b = max(L, Q(rng.choice([0, 0, 1, 3, 6, 12, 24, 42, 80, 250]), 12))
        xi = max(zero, 1-(1+eps)*L)
        d, c, C = row(dstar, xi, opened)
        B, g = b-C, c-C
        assert B >= d
        for k in [zero, c]:
            count_name = "open" if opened else "closed"
            stats[count_name] += 1
            T = ((1-r)*(p+v)-delta*p+(b-d-c)*v+(b-c+k)*U
                 +max(0, c-k-b)*max(0, U-v))
            b0 = b if opened else B
            skip = (b0+c)*p+max(0, b-c+k)*U
            for Y in [p, v/2, 2*U, zero]:
                raw = b0*Y+(b0+k)*min(Y, U)
                assert raw <= (b0+c)*Y+max(0, b-c+k)*U
            if skip <= T:
                stats["omission"] += 1
                continue
            assert (b0+c-1+r+delta)*(p-v) > (2*(1-r)-delta-d-3*c+b-b0)*v
            assert B > half and (p-v)*(B-half) > v
            T0 = (1-r)*(p+v)-delta*p+(B-d)*v+(B+k)*U
            A0, B1 = 1-r+B-d, B+k
            assert A0 >= B1 > 0 and T == T0-g*(v+U)
            if T0-B1*(U-v) <= T:
                stats["cap"] += 1
                continue
            assert v > 0 and U/v < 1+1/(3*(B-sixth)) < 2
            # Arbitrary two-count laws. Positive covariance is allowed.
            x = Q(rng.randint(1, 10), 11)
            low = (v-2*e)*Q(rng.randint(0, 10), 10)
            high = (v-2*e-x*low)/(1-x)
            a0 = Q(rng.randint(0, 10), 10)
            a1 = (1-x*a0)/(1-x)
            if rng.randrange(3) == 0:
                a0 = one+(1-x)*(1-dstar)
                a1 = one-x*(1-dstar)
            else:
                a0 = dstar+(1-dstar)*a0
                a1 = dstar+(1-dstar)*a1
            m0 = U*rng.randint(0, 10)/10
            m1 = U*rng.randint(0, 10)/10
            M = min(U, e+x*m0+(1-x)*m1)
            stats["positive covariance"] += int((a1-a0)*(high-low) > 0)
            law = [(x, a0, low, m0), (1-x, a1, high, m1)]
            Z = sum(pr/(p+V) for pr, a, V, m in law)
            def avg(func):
                return sum(pr*func(a, V, m)/(p+V) for pr, a, V, m in law)/Z
            bar = avg(lambda a, V, m: V)
            hits = avg(lambda a, V, m: m)
            var = avg(lambda a, V, m: (V-bar)**2)
            cov = avg(lambda a, V, m: (V-bar)*m)
            assert p+bar == 1/Z == avg(lambda a, V, m: a*(p+V))
            assert v-bar == 2*e+var/(p+bar)
            assert M <= e+hits+cov/(p+bar)
            assert alpha*M <= v-bar+hits
            def charge(a, V, m):
                return (a-r)*(p+V)-delta*p+(B-d)*V+B1*min(V, U-m)
            trial = min(charge(a, V, m) for pr, a, V, m in law)
            assert trial <= avg(charge) <= T0-A0*(v-bar)-B1*hits <= T0-alpha*B1*M
            if xi:
                sub = charge(1-xi, v+M, zero)
                assert sub <= T0-xi*(p+v)+A0*M
                th = alpha*B1/(A0+alpha*B1)
                assert th*(p+v) > (v+U)/3
                assert min(trial, sub) <= T0-th*xi*(p+v) <= T
                stats["subtree wins"] += int(sub < trial)
            else:
                assert trial <= T
            stats["variance branch"] += 1
    assert len(stats) == 8 and min(stats.values()) > 0
    print("Synthetic conditional checks", dict(stats))


def tiny_pool(d, w):
    """Full pool of Section 3 for small n. Stop if a further round adds nothing."""
    n = len(w)-1
    N = frozenset(range(1, n+1))
    sets = [frozenset(s) for s in subsets(N)]
    seen = set()
    pool = {pack(d, [(0, i) for i in sorted(N)])}
    def add_lists(S):
        for R in sorted(set(d[0])):
            for H in set(w):
                for forced in sets:
                    F = forced | {i for i in N if w[i] > H}
                    key = (S, R, H, F)
                    if key in seen or any(d[0][i] > R for i in F):
                        continue
                    seen.add(key)
                    pool.update(scaled_pool(d, w, R, H, F, S, False))
    add_lists(None)
    done = set()
    for _ in range(5):
        if len(done) == len(pool):
            break
        for B in list(pool-done):
            done.add(B)
            add_lists(N-B[1])
            for F in sets:
                if F <= B[1]:
                    pool.update(scaled_subtrees(d, w, B, F))
    return sorted(pool, key=lambda z: (z[0], z[2]))


def tiny_graph(d, w):
    """Compress the block enumeration by the exact union, testing both orientations."""
    N = frozenset(range(1, len(w)))
    masses = {frozenset(S): weight(w, S) for S in subsets(N)}
    pool = tiny_pool(d, w)
    def raw(path, waiting):
        due = set(waiting)
        val = zero
        for i, j in zip(path, path[1:]):
            due.discard(i)
            val += masses[frozenset(due)]*d[i][j]
        due.discard(path[-1])
        return val, frozenset(due)
    orders = [(raw([0]+list(P), N)[0], P) for P in permutations(sorted(N))]
    opt, order = min(orders)
    singles, pairs = [], []
    for B in pool:
        b, nodes, arcs = B
        path = corrected(d, B, 0)
        singles.append((B, N-nodes, Q(length(d, path), 2), (path, path[::-1])))
        for x in nodes:
            last = corrected(d, B, x)
            D = d[0][x]
            for A in pool:
                if x not in A[1]:
                    continue
                first = traversal(A, 0, x)
                assert length(d, first) <= 2*A[0]-D
                options = (first+last[::-1], [0]+first[::-1]+last+[0])
                pairs.append((B, N-A[1], N-A[1]-nodes,
                              A[0]-Q(D, 2), Q(length(d, last), 2), Q(D, 2), options))
    actions = 0
    for waiting, i in masses.items():
        for _, miss, lc, options in singles:
            out = waiting & miss
            charge = lc*(i+masses[out])
            results = [raw(path, waiting) for path in options]
            assert results[0][1] == results[1][1] == out
            assert sum(v for v, _ in results) <= 2*charge
            actions += 1
        for _, mid, miss, a, b, leg, options in pairs:
            out = waiting & miss
            j, k = masses[waiting & mid], masses[out]
            charge = a*(i+j)+b*(j+k)+leg*(i+k)
            results = [raw(path, waiting) for path in options]
            assert results[0][1] == results[1][1] == out
            assert sum(v for v, _ in results) <= 2*charge
            actions += 1
    def put(table, key, cost, route):
        if key not in table or cost < table[key][0]:
            table[key] = (cost, route)
    def block(y):
        # All lengths 1..6, keep the cheapest prefix per missed set for extension.
        prev = {N: (zero, [])}
        final = {}
        levels = []
        for j in range(1, 7):
            cur = {}
            for incoming, (old, route) in prev.items():
                # W_0 is y even when the nominal input exceeds total weight.
                before = y if j == 1 else min(y, masses[incoming])
                for B, miss, lc, options in singles:
                    out = incoming & miss
                    val = old+lc*(before+min(y, masses[out]))
                    if j == 1 and y > masses[N]:
                        assert val == lc*(y+masses[miss])
                    put(cur, (B, out), val, route+[options])
            if j == 2:
                for B, mid, out, a, b, leg, options in pairs:
                    z, t = min(y, masses[mid]), min(y, masses[out])
                    val = a*(y+z)+b*(z+t)+leg*(y+t)
                    put(cur, (B, out), val, [options])
            prev = {}
            for (B, out), (val, route) in cur.items():
                put(prev, out, val, route)
                put(final, (B, out), val, route)
            levels.append(final.copy())
        return levels
    graph = {}
    for y in set(masses.values()):
        graph[y] = {}
        for (B, out), (val, route) in block(y)[-1].items():
            put(graph[y], min(y, masses[out]), val, route)
    best = {masses[N]: (zero, [])}
    for _ in range(len(graph)-1):
        nxt = best.copy()
        for y, (value, seq) in best.items():
            for out, (delta, route) in graph[y].items():
                put(nxt, out, value+delta, seq+[(out, route)])
        best = nxt
    bound, chosen = best[0]
    due, path = N, [0]
    for state, seq in chosen:
        for options in seq:
            part = min(options, key=lambda r: raw(r, due)[0])
            _, due = raw(part, due)
            path.extend(part)
        assert masses[due] <= state
    actual = raw(list(dict.fromkeys(path)), N)[0]
    assert not due and opt <= actual <= raw(path, N)[0] <= bound < Q("3.46857")*opt
    # Independently minimize costs over all blocks up to j, for (5) and (6).
    arrivals = {i: length(d, (0,)+order[:k])*(1+4*eps) for k, i in enumerate(order, 1)}
    fixed_tests = prices = 0
    def waiting(t):
        return (1+3*eps)*weight(w, {i for i in N if arrivals[i] > t})
    def anchor(t):
        return max([0]+[i for i in N if arrivals[i] <= t],
                   key=lambda i: arrivals.get(i, 0))
    for start in [arrivals[order[0]]/q**2, arrivals[order[0]]/q,
                  arrivals[order[0]], arrivals[order[-1]]/q]:
        y = waiting(start)
        bench = zero
        anchors = set()
        for j, table in enumerate(block(y), 1):
            s, t = start*q**(j-1), start*q**j
            v, u = waiting(s), waiting(t)
            endpoint = anchor(t)
            if endpoint:
                anchors.add(endpoint)
            assert len(anchors) <= j
            D = d[0][anchor(s)]
            dd, c = (zero, zero) if j == 1 else row(D/s, zero, j == 2)[:2]
            for B in pool:
                if not anchors <= B[1]:
                    continue
                b, nodes, arcs = B
                U = masses[N-nodes]
                for k in {zero, c}:
                    trial = min(val+s*k*min(y, masses[out])
                                for (last, out), (val, _) in table.items() if last == B)
                    upper_bound = (bench+b*(v+U)-s*(dd+c)*v-s*(c-k)*U
                                   +max(0, s*(c-k)-b)*max(0, U-v))
                    assert trial <= upper_bound
                    fixed_tests += 1
            bench += t*(v+u)-s*(dd*v+c*(v+u))
            for H in [0, s/12, t, 10*t]:
                val = min(cost+H*min(y, masses[out])
                          for (B, out), (cost, _) in table.items() if u or N <= B[1])
                assert val <= bench+H*u
                prices += 1
    print("Tiny graph: trees, directions, (6), (5), OPT / output / graph",
          len(pool), actions, fixed_tests, prices, str(opt), str(actual), str(bound))


def check_graphs():
    tiny_graph(small_metric(5, 439), [zero, Q(1, 3), Q(3, 2), one, Q(4, 3)])
    tiny_graph(small_metric(4, 117), [zero, one, one, one])
    tiny_graph(small_metric(4, 32), [zero, Q(2, 5), Q(5, 3), Q(3, 4)])
    tiny_graph([[0, 1, 7, 30], [1, 0, 6, 29], [7, 6, 0, 23], [30, 29, 23, 0]],
               [zero, Q(10**12), Q(2, 3), Q(1, 10**12)])


if __name__ == "__main__":
    schedule()
    refined_schedule()
    test_tilings()
    obstruction()
    check_oracle()
    check_local()
    check_parity()
    test_moments()
    check_graphs()
    print("All checks passed.")
