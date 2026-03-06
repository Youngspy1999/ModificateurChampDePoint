import math
from collections import defaultdict

EPS = 1e-12

def dist2(a, b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx*dx + dy*dy

def orient(a, b, c):
    # cross((b-a),(c-a))
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

def circumcircle(a, b, c):
    """
    Return (ux,uy,r2) circumcenter and squared radius.
    If collinear, returns None.
    """
    ax, ay = a
    bx, by = b
    cx, cy = c

    d = 2.0 * (ax*(by-cy) + bx*(cy-ay) + cx*(ay-by))
    if abs(d) < EPS:
        return None

    ax2ay2 = ax*ax + ay*ay
    bx2by2 = bx*bx + by*by
    cx2cy2 = cx*cx + cy*cy

    ux = (ax2ay2*(by-cy) + bx2by2*(cy-ay) + cx2cy2*(ay-by)) / d
    uy = (ax2ay2*(cx-bx) + bx2by2*(ax-cx) + cx2cy2*(bx-ax)) / d
    r2 = (ux-ax)*(ux-ax) + (uy-ay)*(uy-ay)
    return (ux, uy, r2)

def in_circumcircle(p, a, b, c):
    cc = circumcircle(a, b, c)
    if cc is None:
        return False
    ux, uy, r2 = cc
    dx = p[0] - ux
    dy = p[1] - uy
    return dx*dx + dy*dy <= r2 + 1e-9  # little slack

def super_triangle(points):
    """
    Make a huge triangle enclosing all points.
    Returns 3 points.
    """
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    dx = xmax - xmin
    dy = ymax - ymin
    d = max(dx, dy)
    cx = (xmin + xmax) * 0.5
    cy = (ymin + ymax) * 0.5

    # big triangle around bbox
    p1 = (cx - 20*d, cy - d)
    p2 = (cx,        cy + 20*d)
    p3 = (cx + 20*d, cy - d)
    return p1, p2, p3

def bowyer_watson(points):
    """
    Delaunay triangulation.
    points: list[(x,y)]
    Returns list of triangles, each triangle is (i,j,k) indices into pts array.
    """
    # copy points, add super triangle vertices at end
    pts = list(points)
    st1, st2, st3 = super_triangle(pts)
    i1 = len(pts); pts.append(st1)
    i2 = len(pts); pts.append(st2)
    i3 = len(pts); pts.append(st3)

    triangles = [(i1, i2, i3)]

    for pi in range(len(points)):  # only original points
        p = pts[pi]
        bad = []
        for t in triangles:
            a, b, c = pts[t[0]], pts[t[1]], pts[t[2]]
            if in_circumcircle(p, a, b, c):
                bad.append(t)

        # boundary of the polygonal hole: edges that appear once
        edge_count = defaultdict(int)
        for t in bad:
            i, j, k = t
            for e in ((i, j), (j, k), (k, i)):
                e = (e[0], e[1])
                # undirected key for counting
                key = (e[0], e[1]) if e[0] < e[1] else (e[1], e[0])
                edge_count[key] += 1

        boundary = [e for e, cnt in edge_count.items() if cnt == 1]

        # remove bad triangles
        bad_set = set(bad)
        triangles = [t for t in triangles if t not in bad_set]

        # re-triangulate the hole with point pi
        for (u, v) in boundary:
            # ensure CCW for numeric stability (optional)
            if orient(pts[u], pts[v], p) < 0:
                triangles.append((v, u, pi))
            else:
                triangles.append((u, v, pi))

    # remove triangles that include super triangle vertices
    n = len(points)
    triangles = [t for t in triangles if t[0] < n and t[1] < n and t[2] < n]
    return pts[:n], triangles

def alpha_from_radii_percentile(points, percentile=75):
    pts, tris = bowyer_watson(points)
    rs = []
    for (i,j,k) in tris:
        cc = circumcircle(pts[i], pts[j], pts[k])
        if cc is None:
            continue
        _, _, r2 = cc
        r = (r2 ** 0.5)
        rs.append(r)
    if not rs:
        return 1.0
    rs.sort()
    idx = int(round((percentile/100.0) * (len(rs)-1)))
    return rs[max(0, min(len(rs)-1, idx))]

def alpha_shape_boundary(points, alpha):
    """
    points: [(x,y)]
    alpha: radius threshold in same units as points (mm for you)
    Returns boundary edges as undirected pairs of point indices.
    """
    pts, tris = bowyer_watson(points)
    alpha2 = alpha * alpha

    kept = []
    for (i, j, k) in tris:
        cc = circumcircle(pts[i], pts[j], pts[k])
        if cc is None:
            continue
        _, _, r2 = cc
        if r2 <= alpha2:
            kept.append((i, j, k))

    # boundary edges are those belonging to exactly one kept triangle
    edge_count = defaultdict(int)
    for (i, j, k) in kept:
        for a, b in ((i, j), (j, k), (k, i)):
            key = (a, b) if a < b else (b, a)
            edge_count[key] += 1

    boundary_edges = [e for e, cnt in edge_count.items() if cnt == 1]
    return pts, boundary_edges

def stitch_edges_to_loops(boundary_edges):
    """
    boundary_edges: list of undirected edges (u,v) indices.
    Returns list of loops, each loop is list of vertex indices in order.
    """
    adj = defaultdict(list)
    for u, v in boundary_edges:
        adj[u].append(v)
        adj[v].append(u)

    used = set()
    loops = []

    for start in list(adj.keys()):
        # find an unused incident edge to start
        nxts = adj[start]
        found = None
        for v in nxts:
            key = (start, v) if start < v else (v, start)
            if key not in used:
                found = v
                break
        if found is None:
            continue

        loop = [start]
        prev = None
        cur = start
        v = found

        while True:
            key = (cur, v) if cur < v else (v, cur)
            if key in used:
                break
            used.add(key)

            prev, cur = cur, v
            loop.append(cur)

            # choose next neighbor that isn't prev if possible
            nbrs = adj[cur]
            if len(nbrs) == 0:
                break
            if len(nbrs) == 1:
                v = nbrs[0]
            else:
                # in a clean boundary, degree=2
                v = nbrs[0] if nbrs[1] == prev else nbrs[1]

            if cur == start:
                break

        # remove duplicate last=start if present
        if len(loop) >= 2 and loop[-1] == loop[0]:
            loop.pop()
        if len(loop) >= 3:
            loops.append(loop)

    return loops

def polygon_area(poly):
    a = 0.0
    for (x1,y1), (x2,y2) in zip(poly, poly[1:]+poly[:1]):
        a += x1*y2 - x2*y1
    return 0.5*a

def alpha_shape_polygon(points, alpha, force_ccw=True):
    """
    Returns the largest boundary loop as an ordered polygon [(x,y),...]
    """
    pts, edges = alpha_shape_boundary(points, alpha)
    loops = stitch_edges_to_loops(edges)
    if not loops:
        return []

    # choose loop with max absolute area
    polys = []
    for L in loops:
        poly = [pts[i] for i in L]
        polys.append(poly)

    outer = max(polys, key=lambda P: abs(polygon_area(P)))

    if force_ccw and polygon_area(outer) < 0:
        outer.reverse()

    return outer