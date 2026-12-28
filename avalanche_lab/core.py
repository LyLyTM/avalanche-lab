"""Exact census of avalanche (excitation cascade) importance vs static
centrality on every undirected graph with n=5 nodes (2^10 = 1024 graphs).

Motivated by arXiv:2612.39356 (Mantica, Sana, Alberti Archetti): dynamical
indicators of node importance for network avalanches and their correlation
with static centrality measures, which the authors find to form a varied
landscape depending on network class and dynamical regime. Only the abstract
was read; the cascade model, networks and numbers here are our own exact
formalisation, not a reproduction of the paper's model or measurements.

Everything is exact rational arithmetic (fractions.Fraction). Spearman
correlation is reported as (sign, rho^2) because rho itself is generally
irrational; sign and rho^2 are exact.
"""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations

N = 5
EDGES = list(combinations(range(N), 2))  # 10 possible edges


def adjacency(mask, n=N, edges=EDGES):
    adj = [set() for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj[u].add(v)
            adj[v].add(u)
    return adj


def all_graphs(n=N):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield mask, adjacency(mask, n, edges)


# ---------------------------------------------------------------- cascades

def cascade(adj, seeds, rule):
    """Synchronous threshold cascade. rule(kind, value):
    ('abs', T): activate with >= T active neighbours.
    ('frac', f): activate when active neighbours / degree >= f (degree>0).
    Returns (final_active_frozenset, duration_steps, wave_sizes_tuple).
    Seeds are active at step 0; duration counts waves after the seed wave.
    """
    kind, value = rule
    active = set(seeds)
    waves = [len(active)]
    while True:
        new = set()
        for v in range(len(adj)):
            if v in active or not adj[v]:
                continue
            k = len(adj[v] & active)
            if kind == "abs" and k >= value:
                new.add(v)
            elif kind == "frac" and Fraction(k, len(adj[v])) >= value:
                new.add(v)
        if not new:
            break
        active |= new
        waves.append(len(new))
    return frozenset(active), len(waves) - 1, tuple(waves)


REGIMES = [
    ("abs1", ("abs", 1)),
    ("abs2", ("abs", 2)),
    ("abs3", ("abs", 3)),
    ("frac1/3", ("frac", Fraction(1, 3))),
    ("frac1/2", ("frac", Fraction(1, 2))),
    ("frac2/3", ("frac", Fraction(2, 3))),
]


def avalanche_sizes(adj, rule):
    return [len(cascade(adj, {s}, rule)[0]) for s in range(len(adj))]


# ------------------------------------------------------------- centralities

def degree_centrality(adj):
    return [Fraction(len(a)) for a in adj]


def _distances(adj, src):
    dist = {src: 0}
    dq = deque([src])
    while dq:
        u = dq.popleft()
        for w in adj[u]:
            if w not in dist:
                dist[w] = dist[u] + 1
                dq.append(w)
    return dist


def closeness_centrality(adj):
    """Wasserman-Faust closeness, exact: (reached-1)^2 / ((n-1)*sum dist)."""
    n = len(adj)
    out = []
    for s in range(n):
        d = _distances(adj, s)
        reached = len(d)
        if reached <= 1:
            out.append(Fraction(0))
        else:
            out.append(Fraction((reached - 1) ** 2, (n - 1) * sum(d.values())))
    return out


def betweenness_centrality(adj):
    """Exact Brandes betweenness (unnormalised, endpoints excluded)."""
    n = len(adj)
    cb = [Fraction(0)] * n
    for s in range(n):
        stack, pred = [], [[] for _ in range(n)]
        sigma = [0] * n
        sigma[s] = 1
        dist = [-1] * n
        dist[s] = 0
        dq = deque([s])
        while dq:
            u = dq.popleft()
            stack.append(u)
            for w in adj[u]:
                if dist[w] < 0:
                    dist[w] = dist[u] + 1
                    dq.append(w)
                if dist[w] == dist[u] + 1:
                    sigma[w] += sigma[u]
                    pred[w].append(u)
        delta = [Fraction(0)] * n
        while stack:
            w = stack.pop()
            for u in pred[w]:
                delta[u] += Fraction(sigma[u], sigma[w]) * (1 + delta[w])
            if w != s:
                cb[w] += delta[w]
    return [c / 2 for c in cb]  # undirected: each pair counted twice


def walk_centrality(adj, length=3):
    """Katz-style truncated walk count sum_{l=1..L} (A^l 1)_v / 2^l, exact."""
    n = len(adj)
    vec = [Fraction(1)] * n
    total = [Fraction(0)] * n
    for l in range(1, length + 1):
        vec = [sum(vec[w] for w in adj[v]) for v in range(n)]
        for v in range(n):
            total[v] += vec[v] / (2 ** l)
    return total


def pagerank(adj, damping=Fraction(17, 20)):
    """Exact PageRank by rational Gaussian elimination; dangling nodes
    redistribute uniformly. damping = 0.85 exactly."""
    n = len(adj)
    # Solve (I - d * P^T) x = (1-d)/n * 1
    a = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for j in range(n):
        if adj[j]:
            for i in adj[j]:
                a[i][j] -= damping / len(adj[j])
        else:
            for i in range(n):
                a[i][j] -= damping / n
    b = [(1 - damping) / n] * n
    for col in range(n):  # Gauss-Jordan
        piv = next(r for r in range(col, n) if a[r][col] != 0)
        a[col], a[piv] = a[piv], a[col]
        b[col], b[piv] = b[piv], b[col]
        pv = a[col][col]
        a[col] = [x / pv for x in a[col]]
        b[col] /= pv
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
                b[r] -= f * b[col]
    return b


def core_numbers(adj):
    n = len(adj)
    deg = [len(a) for a in adj]
    removed = [False] * n
    core = [0] * n
    for _ in range(n):
        v = min((deg[i], i) for i in range(n) if not removed[i])[1]
        core[v] = deg[v]
        removed[v] = True
        for w in adj[v]:
            if not removed[w]:
                deg[w] = max(deg[w] - 1, core[v]) if deg[w] > core[v] else deg[w]
    return [Fraction(c) for c in core]


CENTRALITIES = [
    ("degree", degree_centrality),
    ("closeness", closeness_centrality),
    ("betweenness", betweenness_centrality),
    ("walks", walk_centrality),
    ("pagerank", pagerank),
    ("core", core_numbers),
]


# -------------------------------------------------------------- correlation

def _average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [Fraction(0)] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = Fraction(i + j, 2) + 1
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman_sign_rho2(xs, ys):
    """Return (sign, rho^2) exact, or None if either side is constant."""
    rx, ry = _average_ranks(xs), _average_ranks(ys)
    n = len(xs)
    mx = sum(rx) / n
    my = sum(ry) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    vx = sum((a - mx) ** 2 for a in rx)
    vy = sum((b - my) ** 2 for b in ry)
    if vx == 0 or vy == 0:
        return None
    sign = 1 if cov > 0 else (-1 if cov < 0 else 0)
    return sign, cov * cov / (vx * vy)


def top_set(values):
    m = max(values)
    return frozenset(i for i, v in enumerate(values) if v == m)


# ------------------------------------------------------------------- tables

def table_size_distribution():
    """Avalanche size distribution over all graphs x seeds, per regime."""
    out = {}
    for name, rule in REGIMES:
        dist = Counter()
        for _, adj in all_graphs():
            for s in range(N):
                dist[len(cascade(adj, {s}, rule)[0])] += 1
        out[name] = dist
    return out


def table_spearman_landscape():
    """Per regime x centrality: distribution of Spearman sign / rho^2 over
    the 1024 graphs (None = constant side, correlation undefined)."""
    out = {}
    graphs = [adj for _, adj in all_graphs()]
    cents = {name: [fn(adj) for adj in graphs] for name, fn in CENTRALITIES}
    for rname, rule in REGIMES:
        sizes = [avalanche_sizes(adj, rule) for adj in graphs]
        for cname, _ in CENTRALITIES:
            perfect = strong = positive = zero = negative = undefined = 0
            rho2_sum = Fraction(0)
            defined = 0
            for gi in range(len(graphs)):
                res = spearman_sign_rho2(cents[cname][gi], sizes[gi])
                if res is None:
                    undefined += 1
                    continue
                sign, rho2 = res
                defined += 1
                rho2_sum += rho2
                if rho2 == 1:
                    perfect += 1
                if rho2 >= Fraction(16, 25):  # |rho| >= 0.8
                    strong += 1
                if sign > 0:
                    positive += 1
                elif sign < 0:
                    negative += 1
                else:
                    zero += 1
            out[(rname, cname)] = dict(
                perfect=perfect, strong=strong, positive=positive, zero=zero,
                negative=negative, undefined=undefined,
                mean_rho2=(rho2_sum / defined if defined else None))
    return out


def table_top1_agreement():
    """How often a centrality's top set intersects / equals the dynamical
    top set (largest avalanche), per regime."""
    out = {}
    graphs = [adj for _, adj in all_graphs()]
    cents = {name: [fn(adj) for adj in graphs] for name, fn in CENTRALITIES}
    for rname, rule in REGIMES:
        sizes = [avalanche_sizes(adj, rule) for adj in graphs]
        dyn_top = [top_set(s) for s in sizes]
        for cname, _ in CENTRALITIES:
            inter = equal = subset = 0
            for gi in range(len(graphs)):
                ct = top_set(cents[cname][gi])
                if ct & dyn_top[gi]:
                    inter += 1
                if ct == dyn_top[gi]:
                    equal += 1
                if ct <= dyn_top[gi]:
                    subset += 1
            out[(rname, cname)] = dict(intersect=inter, equal=equal, subset=subset)
    return out


def table_duration():
    """Joint (size, duration) counts per regime over graphs x seeds."""
    out = {}
    for name, rule in REGIMES:
        joint = Counter()
        for _, adj in all_graphs():
            for s in range(N):
                final, dur, _ = cascade(adj, {s}, rule)
                joint[(len(final), dur)] += 1
        out[name] = joint
    return out


PROTOTYPES = {
    "path5": [(0, 1), (1, 2), (2, 3), (3, 4)],
    "star5": [(0, 1), (0, 2), (0, 3), (0, 4)],
    "cycle5": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)],
    "fork5": [(0, 1), (1, 2), (1, 3), (3, 4)],
    "complete5": list(combinations(range(N), 2)),
    "two_triangles_share_vertex": [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)],
}


def prototype_adj(edges):
    adj = [set() for _ in range(N)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def table_prototypes():
    out = {}
    for pname, edges in PROTOTYPES.items():
        adj = prototype_adj(edges)
        row = {"degree": degree_centrality(adj),
               "betweenness": betweenness_centrality(adj)}
        for rname, rule in REGIMES:
            row[rname] = avalanche_sizes(adj, rule)
        out[pname] = row
    return out


def table_two_seed_synergy():
    """Pairs of seeds: avalanche size vs best single / sum of singles.
    Superadditive = pair size > sum of the two single sizes (capped logic:
    compared raw, so overlap makes superadditivity hard)."""
    out = {}
    for name, rule in REGIMES:
        super_add = beats_best = equal_best = total = 0
        gain_sum = 0
        for _, adj in all_graphs():
            singles = avalanche_sizes(adj, rule)
            for a, b in combinations(range(N), 2):
                pair = len(cascade(adj, {a, b}, rule)[0])
                total += 1
                gain_sum += pair - max(singles[a], singles[b])
                if pair > singles[a] + singles[b]:
                    super_add += 1
                if pair > max(singles[a], singles[b]):
                    beats_best += 1
                if pair == max(singles[a], singles[b]):
                    equal_best += 1
        out[name] = dict(total=total, superadditive=super_add,
                         beats_best=beats_best, equal_best=equal_best,
                         mean_gain=Fraction(gain_sum, total))
    return out


def table_immunisation():
    """Remove one node (by degree top / dynamical top / random-average),
    then measure the largest remaining single-seed avalanche. Ties broken
    by smallest index; also reports best possible removal (oracle)."""
    out = {}
    for name, rule in REGIMES:
        sums = Counter()
        wins = Counter()
        graphs = 0
        for _, adj in all_graphs():
            graphs += 1
            sizes = avalanche_sizes(adj, rule)
            deg = degree_centrality(adj)
            picks = {
                "degree_top": min(top_set(deg)),
                "dynamical_top": min(top_set(sizes)),
            }
            remaining = {}
            for r in range(N):
                sub = [set(a) - {r} for a in adj]
                best = max(
                    (len(cascade(sub, {s}, rule)[0]) for s in range(N) if s != r),
                    default=0)
                remaining[r] = best
            picks["oracle"] = min(range(N), key=lambda r: (remaining[r], r))
            for key, r in picks.items():
                sums[key] += remaining[r]
            sums["random"] += Fraction(sum(remaining.values()), N)
            if remaining[picks["degree_top"]] == remaining[picks["oracle"]]:
                wins["degree_optimal"] += 1
            if remaining[picks["dynamical_top"]] == remaining[picks["oracle"]]:
                wins["dynamical_optimal"] += 1
        out[name] = dict(
            graphs=graphs,
            mean_remaining={k: Fraction(v, graphs) for k, v in sums.items()},
            wins=dict(wins))
    return out


def table_regime_sign_flips():
    """For degree centrality: how many graphs change Spearman sign between
    regimes (the 'varied landscape' made exact)."""
    graphs = [adj for _, adj in all_graphs()]
    deg = [degree_centrality(adj) for adj in graphs]
    signs = {}
    for rname, rule in REGIMES:
        col = []
        for gi, adj in enumerate(graphs):
            res = spearman_sign_rho2(deg[gi], avalanche_sizes(adj, rule))
            col.append(None if res is None else res[0])
        signs[rname] = col
    out = {}
    names = [r for r, _ in REGIMES]
    for a, b in combinations(names, 2):
        flips = both_defined = 0
        for gi in range(len(graphs)):
            sa, sb = signs[a][gi], signs[b][gi]
            if sa is None or sb is None:
                continue
            both_defined += 1
            if sa != sb:
                flips += 1
        out[(a, b)] = dict(flips=flips, both_defined=both_defined)
    # graphs whose degree correlation takes all three signs across regimes
    all_three = sum(
        1 for gi in range(len(graphs))
        if {signs[r][gi] for r in names} >= {-1, 0, 1})
    out["all_three_signs"] = all_three
    return out


def table_pair_importance():
    """Absolute thresholds >= 2 make single-seed avalanches degenerate (a
    lone seed gives every neighbour at most 1 active neighbour), so node
    importance must be read from seed PAIRS: mean avalanche size of pairs
    containing v. Spearman of that indicator vs each centrality, abs2."""
    rule = ("abs", 2)
    graphs = [adj for _, adj in all_graphs()]
    cents = {name: [fn(adj) for adj in graphs] for name, fn in CENTRALITIES}
    importance = []
    for adj in graphs:
        totals = [Fraction(0)] * N
        for a, b in combinations(range(N), 2):
            size = len(cascade(adj, {a, b}, rule)[0])
            totals[a] += size
            totals[b] += size
        importance.append([t / (N - 1) for t in totals])
    out = {}
    for cname, _ in CENTRALITIES:
        perfect = positive = negative = undefined = 0
        rho2_sum = Fraction(0)
        defined = 0
        for gi in range(len(graphs)):
            res = spearman_sign_rho2(cents[cname][gi], importance[gi])
            if res is None:
                undefined += 1
                continue
            sign, rho2 = res
            defined += 1
            rho2_sum += rho2
            if rho2 == 1:
                perfect += 1
            if sign > 0:
                positive += 1
            elif sign < 0:
                negative += 1
        out[cname] = dict(perfect=perfect, positive=positive,
                          negative=negative, undefined=undefined,
                          mean_rho2=(rho2_sum / defined if defined else None))
    # distribution of pair avalanche sizes themselves
    dist = Counter()
    for adj in graphs:
        for a, b in combinations(range(N), 2):
            dist[len(cascade(adj, {a, b}, rule)[0])] += 1
    out["pair_size_dist"] = dict(sorted(dist.items()))
    return out


def table_weighted_cycle():
    """Link intensity: cycle5 with edge weights in {1,2,3} (243 assignments).
    Weighted cascade: activate when summed active-neighbour weight >= T.
    Strength (weighted degree) vs avalanche size Spearman."""
    cyc = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    out = {}
    for threshold in (2, 3, 4):
        dist = Counter()
        perfect = positive = negative = undefined = 0
        for code in range(3 ** 5):
            w = {}
            digits, x = [], code
            for _ in range(5):
                digits.append(x % 3 + 1)
                x //= 3
            for i, (u, v) in enumerate(cyc):
                w[(u, v)] = w[(v, u)] = digits[i]
            strength = [sum(w[(v, u)] for u in range(N) if (v, u) in w)
                        for v in range(N)]
            sizes = []
            for s in range(N):
                active = {s}
                while True:
                    new = {v for v in range(N) if v not in active
                           and sum(w[(v, u)] for u in active if (v, u) in w)
                           >= threshold}
                    if not new:
                        break
                    active |= new
                sizes.append(len(active))
                dist[len(active)] += 1
            res = spearman_sign_rho2([Fraction(x) for x in strength], sizes)
            if res is None:
                undefined += 1
            else:
                sign, rho2 = res
                if rho2 == 1:
                    perfect += 1
                if sign > 0:
                    positive += 1
                elif sign < 0:
                    negative += 1
        out[threshold] = dict(dist=dict(sorted(dist.items())), perfect=perfect,
                              positive=positive, negative=negative,
                              undefined=undefined)
    return out


def table_participation():
    """Dynamical importance as participation: fraction of (graph, seed)
    avalanches that include node v, by node degree. Exact counts."""
    out = {}
    for name, rule in REGIMES:
        by_degree = {d: [0, 0] for d in range(N)}  # degree -> [included, total]
        for _, adj in all_graphs():
            deg = [len(a) for a in adj]
            for s in range(N):
                final, _, _ = cascade(adj, {s}, rule)
                for v in range(N):
                    if v == s:
                        continue
                    by_degree[deg[v]][1] += 1
                    if v in final:
                        by_degree[deg[v]][0] += 1
        out[name] = {d: (Fraction(inc, tot) if tot else None)
                     for d, (inc, tot) in by_degree.items()}
    return out
