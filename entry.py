"""entry.py - design a railway from population data only.

Usage: python entry.py city.json network.json

One generic, deterministic recipe for every city (no city names, no stored
networks, no internet):

  1. Core: a Euclidean MST over the population peaks, then greedy chords
     (Delaunay candidates) until the peak graph is 2-edge-connected and the
     mean peak-to-peak detour is well below a real railway's.  A small local
     search then removes or swaps edges that the constraints do not need.
  2. Coverage: tree branches grown from the core along a 1 km lattice of
     populated cells (and from points along the core's own track), always
     taking the boundary step with the most newly served people per km until
     the target share of people lives within 1 km of track.
  3. Output nodes, links and the node number of every peak.
"""
import json, math, sys
import numpy as np
from scipy.spatial import cKDTree, Delaunay
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import cdist

# ---- one recipe for every city ----
COV_TARGET = 0.78       # share of people within 1 km of track (real railways: ~0.5-0.75)
DETOUR_TARGET = 1.30    # mean network/straight distance over all peak pairs
LATTICE_R = 1.60        # km, neighbour radius for candidate lattice links
COVER_R = 0.98          # km, conservative service radius used while designing
ATTACH_R = 1.25         # km, how far from the core a coverage branch may start
CHORD_CUT_W = 10.0      # weight of cut-off reduction against detour reduction
LS_TIME_EDGES = 26      # cap on local-search swap candidates per removed edge


def seg_within(cells, a, b, r):
    """Boolean mask of points within distance r of segment ab."""
    ax, ay = float(a[0]), float(a[1])
    bx, by = float(b[0]), float(b[1])
    vx, vy = bx - ax, by - ay
    L2 = vx * vx + vy * vy
    px = cells[:, 0] - ax
    py = cells[:, 1] - ay
    if L2 <= 0:
        t = np.zeros(len(cells))
    else:
        t = np.clip((px * vx + py * vy) / L2, 0.0, 1.0)
    dx = px - t * vx
    dy = py - t * vy
    return dx * dx + dy * dy <= r * r + 1e-9


def floyd(D, n):
    D = D.copy()
    for k in range(n):
        D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    return D


class CoreMetrics:
    """Length, mean detour and cut-off share of a graph whose nodes are the peaks."""
    def __init__(self, P):
        self.P = P
        self.n = len(P)
        EU = cdist(P, P).astype(float)
        np.fill_diagonal(EU, 1.0)
        self.EU = EU
        self.iu = np.triu_indices(self.n, 1)
        self.DIST = np.zeros((self.n, self.n))
        for i in range(self.n):
            for j in range(i + 1, self.n):
                self.DIST[i, j] = self.DIST[j, i] = math.dist(P[i], P[j])

    def evaluate(self, edges):
        n = self.n
        D = np.full((n, n), np.inf)
        np.fill_diagonal(D, 0.0)
        ln = 0.0
        for a, b in edges:
            d = self.DIST[a, b]
            ln += d
            if d < D[a, b]:
                D[a, b] = D[b, a] = d
        F = floyd(D, n)
        if not np.isfinite(F[self.iu]).all():
            return 1e9, 1e9, 9.9
        det = float(np.mean(F[self.iu] / self.EU[self.iu]))
        cut = 0.0
        if edges:
            adj = [[] for _ in range(n)]
            for i, (a, b) in enumerate(edges):
                adj[a].append((b, i)); adj[b].append((a, i))
            for i, (a, b) in enumerate(edges):
                seen = [False] * n
                stack = [a]; seen[a] = True
                while stack:
                    u = stack.pop()
                    for v, j in adj[u]:
                        if j != i and not seen[v]:
                            seen[v] = True; stack.append(v)
                if not all(seen):
                    cut += self.DIST[a, b]
        return ln, det, cut / max(ln, 1e-9)


def chord_candidates(P, E):
    n = len(P)
    C = set()
    tri = Delaunay(P)
    for t in tri.simplices:
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2])):
            a, b = int(a), int(b)
            if a != b:
                C.add((min(a, b), max(a, b)))
    # a few nearest neighbours per peak so local chords exist even without Delaunay
    for i in range(n):
        d = np.hypot(*(P - P[i]).T)
        for j in np.argsort(d)[1:5]:
            j = int(j)
            C.add((min(i, j), max(i, j)))
    C -= set(E)
    return sorted(C)


def build_core(P, cm, detour_target):
    """MST + greedy chords until 2-edge-connected and mean detour <= target."""
    M = minimum_spanning_tree(cdist(P, P)).tocoo()
    E = set()
    for a, b in zip(M.row, M.col):
        a, b = int(a), int(b)
        E.add((min(a, b), max(a, b)))
    C = chord_candidates(P, E)
    ln, det, cut = cm.evaluate(E)
    while cut > 0 or det > detour_target:
        best = None
        for x in C:
            if x in E:
                continue
            L = cm.DIST[x[0], x[1]]
            E.add(x)
            l2, d2, c2 = cm.evaluate(E)
            E.discard(x)
            val = (CHORD_CUT_W * (cut - c2) * (ln / max(l2, 1e-9)) + max(0.0, det - d2)) / L
            if best is None or val > best[0]:
                best = (val, x)
        if best is None:
            break
        E.add(best[1])
        ln, det, cut = cm.evaluate(E)
    # local search: drop or swap edges the constraints do not need
    ln, det, cut = cm.evaluate(E)
    improved = True
    rounds = 0
    while improved and rounds < 6:
        improved = False
        rounds += 1
        for x in sorted(E, key=lambda z: -cm.DIST[z[0], z[1]]):
            E2 = E - {x}
            l2, d2, c2 = cm.evaluate(E2)
            if c2 == 0 and d2 <= detour_target and l2 < ln - 1e-9:
                E, ln, det, cut = E2, l2, d2, c2
                improved = True
        for x in sorted(E, key=lambda z: -cm.DIST[z[0], z[1]]):
            base = E - {x}
            lb, db, cb = cm.evaluate(base)
            best = None
            cnt = 0
            for y in C:
                if y in E:
                    continue
                Ly = cm.DIST[y[0], y[1]]
                if lb + Ly >= ln - 1e-9:
                    continue
                cnt += 1
                if cnt > LS_TIME_EDGES:
                    break
                E2 = base | {y}
                l2, d2, c2 = cm.evaluate(E2)
                if c2 == 0 and d2 <= detour_target:
                    if best is None or l2 < best[0]:
                        best = (l2, y, d2)
            if best is not None:
                E = base | {best[1]}
                ln, det, cut = best[0], best[2], 0.0
                improved = True
        C = [y for y in C if y not in E]
    return sorted(E)


def grow(P, cells, core, tree):
    N = len(cells); tot = cells[:, 2].sum()
    peak_node = []
    for p in P:
        d, i = tree.query(p)
        peak_node.append(int(i) if d < 1e-6 else -1)

    pairs = sorted(tree.query_pairs(LATTICE_R))
    E = np.array(pairs, int)
    LEN = np.hypot(*(cells[E[:, 0], :2] - cells[E[:, 1], :2]).T)
    cov = [None] * len(E)
    for k, (i, j) in enumerate(E):
        a, b = cells[i, :2], cells[j, :2]
        idx = np.array(tree.query_ball_point((a + b) / 2, 1.0 + LATTICE_R / 2 + 0.1), int)
        cov[k] = idx[seg_within(cells[idx, :2], a, b, COVER_R)]
    adj = [[] for _ in range(N)]
    for k, (i, j) in enumerate(E):
        adj[i].append(k); adj[j].append(k)

    covered = np.zeros(N, bool)
    for a, b in core:
        covered |= seg_within(cells[:, :2], P[a], P[b], COVER_R)

    # nearest point on the core's track for each cell (attachment candidates)
    sd = np.full(N, 1e9); sp = np.zeros((N, 2)); st = np.zeros(N); se = np.full(N, -1)
    for si, (a, b) in enumerate(core):
        a2 = P[a]; b2 = P[b]
        v = b2 - a2; L2 = float(v @ v)
        if L2 <= 0:
            continue
        t = np.clip(((cells[:, :2] - a2) @ v) / L2, 0.0, 1.0)
        p = a2 + np.outer(t, v)
        d = np.hypot(*(cells[:, :2] - p).T)
        m = d < sd
        sd[m] = d[m]; sp[m] = p[m]; st[m] = t[m]; se[m] = si
    att_cells = [i for i in range(N) if sd[i] <= ATTACH_R and i not in peak_node]
    att_cov = []
    for cid in att_cells:
        a = cells[cid, :2]; p = sp[cid]
        idx = np.array(tree.query_ball_point((a + p) / 2, COVER_R + sd[cid] / 2 + 0.05), int)
        att_cov.append(idx[seg_within(cells[idx, :2], a, p, COVER_R)])

    nodes_used = set(i for i in peak_node if i >= 0)
    lat_sel = []
    att_sel = []          # (cell index, core edge index, t, point)

    while cells[covered, 2].sum() / tot < COV_TARGET:
        best = None
        seen = set()
        for n in nodes_used:
            for k in adj[n]:
                if k in seen:
                    continue
                seen.add(k)
                i, j = int(E[k, 0]), int(E[k, 1])
                if i in nodes_used and j in nodes_used:
                    continue
                m = cov[k]
                new = m[~covered[m]]
                if len(new) == 0:
                    continue
                g = cells[new, 2].sum() / LEN[k]
                if best is None or g > best[0]:
                    best = (g, 0, k, new, i, j)
        for q, cid in enumerate(att_cells):
            if cid in nodes_used:
                continue
            m = att_cov[q]
            new = m[~covered[m]]
            if len(new) == 0:
                continue
            g = cells[new, 2].sum() / max(sd[cid], 0.05)
            if best is None or g > best[0]:
                best = (g, 1, q, new, cid, None)
        if best is None:
            break
        if best[1] == 0:
            g, _, k, new, i, j = best
            lat_sel.append(int(k))
            covered[new] = True
            nodes_used.add(i); nodes_used.add(j)
        else:
            g, _, q, new, cid, _ = best
            att_sel.append((cid, int(se[cid]), float(st[cid]), sp[cid].copy()))
            covered[new] = True
            nodes_used.add(cid)
    return peak_node, E, LEN, lat_sel, att_sel, nodes_used


def assemble(P, cells, core, peak_node, E, lat_sel, att_sel, nodes_used):
    out_nodes = []
    # peaks first: node k = peak k (exact coordinates)
    for k, p in enumerate(P):
        out_nodes.append([float(p[0]), float(p[1])])
    cell_id = {}
    for i, pn in enumerate(peak_node):
        if pn >= 0:
            cell_id[pn] = i
    for i in nodes_used:
        if i not in cell_id:
            cell_id[i] = len(out_nodes)
            out_nodes.append([float(cells[i, 0]), float(cells[i, 1])])
    # attachment points on core edges: create a node and split the edge there
    att_by_edge = {}
    extra_links = []
    for cid, ei, t, p in att_sel:
        a, b = core[ei]
        if t <= 1e-6:
            extra_links.append([cell_id[cid], a]); continue
        if t >= 1.0 - 1e-6:
            extra_links.append([cell_id[cid], b]); continue
        nid = len(out_nodes)
        out_nodes.append([float(p[0]), float(p[1])])
        att_by_edge.setdefault(ei, []).append((t, nid))
        extra_links.append([cell_id[cid], nid])

    links = []
    for ei, (a, b) in enumerate(core):
        pts = [(0.0, a)] + sorted(att_by_edge.get(ei, []), key=lambda z: z[0]) + [(1.0, b)]
        for q in range(len(pts) - 1):
            u, v = pts[q][1], pts[q + 1][1]
            if u != v and math.dist(out_nodes[u], out_nodes[v]) > 1e-7:
                links.append([int(u), int(v)])
    links += extra_links
    # lattice edges
    for k in lat_sel:
        i, j = int(E[k, 0]), int(E[k, 1])
        u, v = cell_id[i], cell_id[j]
        if u != v:
            links.append([int(u), int(v)])
    # dedupe
    seen = set(); L2 = []
    for a, b in links:
        key = (min(a, b), max(a, b))
        if a == b or key in seen:
            continue
        seen.add(key); L2.append([int(a), int(b)])
    return {"nodes": out_nodes, "links": L2, "peaks": list(range(len(P)))}


def solve(city):
    cells = np.array(city["people"], float)
    P = np.array(city["peaks"], float)
    tree = cKDTree(cells[:, :2])
    cm = CoreMetrics(P)
    core = build_core(P, cm, DETOUR_TARGET)
    peak_node, E, LEN, lat_sel, att_sel, nodes_used = grow(P, cells, core, tree)
    return assemble(P, cells, core, peak_node, E, lat_sel, att_sel, nodes_used)


def main():
    city = json.load(open(sys.argv[1]))
    net = solve(city)
    json.dump(net, open(sys.argv[2], "w"))


if __name__ == "__main__":
    main()
