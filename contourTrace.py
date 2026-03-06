import math
from collections import defaultdict, deque

EPS = 1e-12

def _median(vals):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    if not vals:
        return None
    vals.sort()
    return vals[len(vals)//2]

def estimate_pitch_xy(points, sample_cap=2000):
    """
    Estimate pitch separately in X and Y (your data has ~0.24 in X, ~0.26 in Y).
    Uses nearest-neighbor differences along each axis (robust median of small deltas).
    """
    pts = points[:]
    if len(pts) > sample_cap:
        step = max(1, len(pts)//sample_cap)
        pts = pts[::step]

    xs = sorted({p[0] for p in pts})
    ys = sorted({p[1] for p in pts})

    dx = [abs(xs[i+1] - xs[i]) for i in range(len(xs)-1)]
    dy = [abs(ys[i+1] - ys[i]) for i in range(len(ys)-1)]

    px = _median([d for d in dx if d > EPS])
    py = _median([d for d in dy if d > EPS])

    if px is None: px = 1.0
    if py is None: py = 1.0
    return px, py

def quantize_points(points, px, py):
    """
    Map points to grid cell indices (i,j) where each cell is px x py.
    We use point->cell-center convention: point at cell center (i+0.5, j+0.5).
    Returns:
      cells: set[(i,j)]
      meta: (px, py, x0, y0, min_i, min_j)
    """
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    if not xs:
        return set(), (px, py, 0.0, 0.0, 0, 0)

    # initial origin at min, then compute indices
    xmin, ymin = min(xs), min(ys)

    ij = []
    for x, y in points:
        i = int(round((x - xmin) / px))
        j = int(round((y - ymin) / py))
        ij.append((i, j, x, y))

    min_i = min(i for i, _, _, _ in ij)
    min_j = min(j for _, j, _, _ in ij)

    # shift so indices start near 0 (keeps arrays small)
    cells = set()
    for i, j, _, _ in ij:
        cells.add((i - min_i, j - min_j))

    # choose x0,y0 so that cell centers map near original points
    # point ≈ x0 + (i+0.5)*px
    # => x0 ≈ x - (i+0.5)*px
    # estimate from first few points
    x0s, y0s = [], []
    for (i, j, x, y) in ij[: min(200, len(ij))]:
        ii = i - min_i
        jj = j - min_j
        x0s.append(x - (ii + 0.5)*px)
        y0s.append(y - (jj + 0.5)*py)
    x0 = _median(sorted(x0s)) if x0s else xmin
    y0 = _median(sorted(y0s)) if y0s else ymin

    return cells, (px, py, x0, y0, min_i, min_j)

def dilate(cells, r=1):
    """
    Morphological dilation on cell set (Chebyshev radius r).
    r=1 closes tiny scan gaps nicely.
    """
    if r <= 0:
        return set(cells)
    out = set(cells)
    for (i, j) in cells:
        for di in range(-r, r+1):
            for dj in range(-r, r+1):
                out.add((i+di, j+dj))
    return out
"""
def bridge_axis_gaps(cells, max_gap_i=0, max_gap_j=0):
    
    Fill short gaps along X (rows) and Y (columns) on the boundary cell set.
    This is the key fix for "missing multiple Y at same X".
    
    out = set(cells)

    if max_gap_j > 0:
        by_col = defaultdict(list)
        for i, j in out:
            by_col[i].append(j)
        for i, ys in by_col.items():
            ys.sort()
            for a, b in zip(ys, ys[1:]):
                # gap cells missing between a..b is (b-a-1)
                if b - a - 1 <= max_gap_j:
                    for jj in range(a, b + 1):
                        out.add((i, jj))

    if max_gap_i > 0:
        by_row = defaultdict(list)
        for i, j in out:
            by_row[j].append(i)
        for j, xs in by_row.items():
            xs.sort()
            for a, b in zip(xs, xs[1:]):
                if b - a - 1 <= max_gap_i:
                    for ii in range(a, b + 1):
                        out.add((ii, j))

    return out
   """
def bridge_axis_gaps_supported(cells, max_gap_i, max_gap_j, support=1):
    """
    Bridge long missing runs along rows/cols, but only if neighbors support it.

    support=2 means: require at least 2 nearby columns (or rows) to have
    samples near both endpoints -> prevents bridging across empty interior.
    """
    out = set(cells)

    # ---- helper: does neighbor columns support endpoints? ----
    by_col = defaultdict(set)
    by_row = defaultdict(set)
    for i, j in out:
        by_col[i].add(j)
        by_row[j].add(i)

    def col_support(i, a, b):
        ok = 0
        for di in (-2, -1, 1, 2):
            js = by_col.get(i+di)
            if not js:
                continue
            # need samples close to both endpoints
            if any(abs(j-a) <= 1 for j in js) and any(abs(j-b) <= 1 for j in js):
                ok += 1
                if ok >= support:
                    return True
        return False

    def row_support(j, a, b):
        ok = 0
        for dj in (-2, -1, 1, 2):
            iset = by_row.get(j+dj)
            if not iset:
                continue
            if any(abs(i-a) <= 1 for i in iset) and any(abs(i-b) <= 1 for i in iset):
                ok += 1
                if ok >= support:
                    return True
        return False

    # ---- bridge Y gaps in each column (same i) ----
    cols = defaultdict(list)
    for i, j in out:
        cols[i].append(j)
    for i, ys in cols.items():
        ys.sort()
        for a, b in zip(ys, ys[1:]):
            missing = b - a - 1
            if missing <= 0:
                continue
            if missing <= max_gap_j:
                # if gap is big, require support
                if missing > 3 and not col_support(i, a, b):
                    continue
                for jj in range(a, b+1):
                    out.add((i, jj))

    # ---- bridge X gaps in each row (same j) ----
    rows = defaultdict(list)
    for i, j in out:
        rows[j].append(i)
    for j, xs in rows.items():
        xs.sort()
        for a, b in zip(xs, xs[1:]):
            missing = b - a - 1
            if missing <= 0:
                continue
            if missing <= max_gap_i:
                if missing > 3 and not row_support(j, a, b):
                    continue
                for ii in range(a, b+1):
                    out.add((ii, j))

    return out




def fill_interior_flood(boundary_cells):
    """
    Flood fill outside on the grid, then interior = cells not reachable from outside.
    Returns a filled set (boundary + interior).
    """
    if not boundary_cells:
        return set()

    min_i = min(i for i, j in boundary_cells) - 1
    max_i = max(i for i, j in boundary_cells) + 1
    min_j = min(j for i, j in boundary_cells) - 1
    max_j = max(j for i, j in boundary_cells) + 1

    def in_box(i, j):
        return (min_i <= i <= max_i) and (min_j <= j <= max_j)

    start = (min_i, min_j)
    q = deque([start])
    outside = {start}

    while q:
        i, j = q.popleft()
        for di, dj in ((1,0), (-1,0), (0,1), (0,-1)):
            ni, nj = i + di, j + dj
            if not in_box(ni, nj):
                continue
            if (ni, nj) in outside:
                continue
            if (ni, nj) in boundary_cells:  # boundary blocks flood
                continue
            outside.add((ni, nj))
            q.append((ni, nj))

    filled = set(boundary_cells)
    for i in range(min_i, max_i + 1):
        for j in range(min_j, max_j + 1):
            if (i, j) in boundary_cells:
                continue
            if (i, j) in outside:
                continue
            filled.add((i, j))

    return filled











def scanline_fill_from_boundary(edge_cells):
    """
    Convert boundary-only cells into a filled interior using even-odd scanline fill per row.
    Assumes the boundary is reasonably closed (dilation helps).
    """
    if not edge_cells:
        return set()

    by_row = defaultdict(list)
    for i, j in edge_cells:
        by_row[j].append(i)

    filled = set()
    for j, xs in by_row.items():
        xs.sort()
        # even-odd: fill between pairs
        # if odd count due to gaps, we skip the last
        for k in range(0, len(xs)-1, 2):
            a = xs[k]
            b = xs[k+1]
            if b < a:
                a, b = b, a
            for i in range(a, b+1):
                filled.add((i, j))

    # Optional: connect vertically so interior becomes solid-ish.
    # (helps if your boundary is sparse along rows)
    # Fill vertical spans between filled cells in same column.
    by_col = defaultdict(list)
    for i, j in filled:
        by_col[i].append(j)
    for i, ys in by_col.items():
        ys.sort()
        for k in range(0, len(ys)-1, 2):
            a = ys[k]
            b = ys[k+1]
            for j in range(a, b+1):
                filled.add((i, j))

    return filled

def extract_boundary_edges(filled_cells):
    """
    For each filled cell (i,j), add oriented boundary edges where neighbor is empty.
    Grid vertices are integer lattice points.
    Edges are ((x0,y0)->(x1,y1)) in grid coords.
    """
    edges = []
    S = filled_cells
    for (i, j) in S:
        # cell corners: (i,j) to (i+1,j+1)
        # neighbor checks (4-neigh)
        if (i, j-1) not in S:  # bottom edge
            edges.append(((i, j), (i+1, j)))
        if (i+1, j) not in S:  # right edge
            edges.append(((i+1, j), (i+1, j+1)))
        if (i, j+1) not in S:  # top edge
            edges.append(((i+1, j+1), (i, j+1)))
        if (i-1, j) not in S:  # left edge
            edges.append(((i, j+1), (i, j)))
    return edges

from collections import defaultdict

def stitch_edges_to_loops_leftmost(edges):
    """
    Stitch oriented grid edges into loops, deterministically.
    At each vertex, choose the next edge that is the most-left turn
    relative to the current direction (keeps interior on the left).

    Returns: list of loops, each loop is list of vertices (grid coords)
             without repeating last vertex.
    """
    if not edges:
        return []

    # adjacency: a -> list of b
    nxt = defaultdict(list)
    for a, b in edges:
        nxt[a].append(b)

    # direction encoding in CCW order: E(0), N(1), W(2), S(3)
    def dir_idx(a, b):
        dx = b[0] - a[0]
        dy = b[1] - a[1]
        if dx == 1 and dy == 0:   return 0  # E
        if dx == 0 and dy == 1:   return 1  # N
        if dx == -1 and dy == 0:  return 2  # W
        if dx == 0 and dy == -1:  return 3  # S
        return None  # not a grid edge (shouldn't happen)

    # preference order of turns given previous direction d:
    # left, straight, right, back
    def turn_preference(d):
        return [(d + 1) % 4, d, (d + 3) % 4, (d + 2) % 4]

    used = set()
    loops = []

    for start_a, start_b in edges:
        if (start_a, start_b) in used:
            continue

        start = start_a
        cur = start_a
        prev_dir = dir_idx(start_a, start_b)
        if prev_dir is None:
            continue

        loop = [cur]

        safety = 0
        while safety < 500000:
            safety += 1
            candidates = nxt.get(cur, [])
            if not candidates:
                break

            prefs = turn_preference(prev_dir)

            # choose unused outgoing edge with best (lowest) preference rank
            best_b = None
            best_rank = 999
            best_dir = None

            for b in candidates:
                if (cur, b) in used:
                    continue
                d = dir_idx(cur, b)
                if d is None:
                    continue
                # rank by turn preference
                try:
                    rank = prefs.index(d)
                except ValueError:
                    rank = 999
                if rank < best_rank:
                    best_rank = rank
                    best_b = b
                    best_dir = d

            if best_b is None:
                break

            used.add((cur, best_b))
            cur = best_b
            prev_dir = best_dir

            if cur == start:
                # closed loop completed
                if len(loop) >= 3:
                    loops.append(loop)
                break

            loop.append(cur)

    return loops

def polygon_area_grid(loop):
    s = 0
    n = len(loop)
    for i in range(n):
        x1, y1 = loop[i]
        x2, y2 = loop[(i+1) % n]
        s += x1*y2 - y1*x2
    return 0.5*s

def grid_to_world(loop, meta):
    px, py, x0, y0, _, _ = meta
    # vertices are on cell corners (integer grid)
    return [(x0 + vx*px, y0 + vy*py) for (vx, vy) in loop]

def reconstruct_polygon_from_scan(points_xy,
                                  close_radius_cells=2,   # wall thickness, small
                                  bridge_gap_mm=2.0,      # how big a dropout you will bridge (mm)
                                  do_fill=True,
                                  force_ccw=True):
    """
    Main API (robust to missing samples):
      - estimates pitch in x/y,
      - quantizes to grid,
      - bridges long missing runs along rows/cols,
      - dilates a bit to make barrier watertight,
      - flood-fills interior,
      - extracts outer boundary loop.
    """
    if not points_xy or len(points_xy) < 3:
        return []

    px, py = estimate_pitch_xy(points_xy)
    boundary_cells, meta = quantize_points(points_xy, px, py)
    if not boundary_cells:
        return []

    # Convert "how big dropout to bridge" from mm -> cells (separate for x/y)
    gap_i = int(math.ceil(bridge_gap_mm / px))  # along X in rows
    gap_j = int(math.ceil(bridge_gap_mm / py))  # along Y in cols

    # 1) BRIDGE FIRST (this is what fixes "missing multiple Y at same X")
    boundary_cells = bridge_axis_gaps_supported(
        boundary_cells,
        max_gap_i=gap_i,
        max_gap_j=gap_j
    )

    # 2) then DILATE a LITTLE (don’t use big values here, it bloats geometry)
    boundary_cells = dilate(boundary_cells, r=close_radius_cells)

    # 3) fill interior (flood fill)
    if do_fill:
        filled = fill_interior_flood(boundary_cells)
        if not filled:
            filled = boundary_cells
    else:
        filled = boundary_cells

    # 4) boundary extraction (your existing code)
    edges = extract_boundary_edges(filled)
    loops = stitch_edges_to_loops_leftmost(edges)
    if not loops:
        return []

    best = None
    bestA = -1.0
    for L in loops:
        A = abs(polygon_area_grid(L))
        if A > bestA:
            bestA = A
            best = L

    poly = grid_to_world(best, meta)

    if force_ccw:
        s = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i+1) % n]
            s += x1*y2 - y1*x2
        if 0.5*s < 0:
            poly.reverse()

    return poly

import math

def _dist_point_to_segment2(p, a, b):
    px, py = p
    ax, ay = a
    bx, by = b
    vx = bx - ax
    vy = by - ay
    wx = px - ax
    wy = py - ay
    vv = vx*vx + vy*vy
    if vv <= 1e-18:
        dx = px - ax
        dy = py - ay
        return dx*dx + dy*dy
    t = (wx*vx + wy*vy) / vv
    if t < 0.0:
        cx, cy = ax, ay
    elif t > 1.0:
        cx, cy = bx, by
    else:
        cx = ax + t*vx
        cy = ay + t*vy
    dx = px - cx
    dy = py - cy
    return dx*dx + dy*dy

def _rdp_open(poly, eps):
    """RDP for an open polyline."""
    if len(poly) <= 2:
        return poly[:]
    a = poly[0]
    b = poly[-1]
    best_i = -1
    best_d2 = -1.0
    for i in range(1, len(poly)-1):
        d2 = _dist_point_to_segment2(poly[i], a, b)
        if d2 > best_d2:
            best_d2 = d2
            best_i = i
    if best_d2 <= eps*eps:
        return [a, b]
    left = _rdp_open(poly[:best_i+1], eps)
    right = _rdp_open(poly[best_i:], eps)
    return left[:-1] + right

def rdp_closed(poly, eps):
    """RDP simplification for closed polygon (poly without repeated last)."""
    n = len(poly)
    if n < 4:
        return poly[:]
    # choose a split point far from poly[0] to stabilize
    far_i = max(range(n), key=lambda i: (poly[i][0]-poly[0][0])**2 + (poly[i][1]-poly[0][1])**2)
    open_line = poly[far_i:] + poly[:far_i+1]
    simp = _rdp_open(open_line, eps)
    # remove duplicate end
    if len(simp) >= 2 and simp[0] == simp[-1]:
        simp = simp[:-1]
    return simp

def remove_collinear(poly, angle_eps=1e-12):
    """Remove points that are exactly collinear with neighbors."""
    if len(poly) < 3:
        return poly[:]
    out = []
    n = len(poly)
    for i in range(n):
        a = poly[(i-1) % n]
        b = poly[i]
        c = poly[(i+1) % n]
        # cross of (b-a) and (c-b)
        cross = (b[0]-a[0])*(c[1]-b[1]) - (b[1]-a[1])*(c[0]-b[0])
        if abs(cross) > angle_eps:
            out.append(b)
    return out

def clean_polygon(poly, eps_simplify):
    """
    eps_simplify in your units (mm). Typical: 0.5 to 2.0 depending on noise.
    """
    if len(poly) < 3:
        return poly[:]
    p = poly[:]

    # 1) drop consecutive duplicates
    out = [p[0]]
    for q in p[1:]:
        if q != out[-1]:
            out.append(q)
    p = out
    if len(p) >= 2 and p[0] == p[-1]:
        p = p[:-1]

    # 2) remove collinear points (kills stair steps)
    p = remove_collinear(p, angle_eps=1e-10)

    # 3) RDP simplify
    p = rdp_closed(p, eps=eps_simplify)

    # 4) again remove collinear after simplify
    p = remove_collinear(p, angle_eps=1e-10)

    return p