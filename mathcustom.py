
#Fonction mathematique 2d pour faciliter traitement
import math

ESP = 1e-9

def absf(x) :
    return -x if x < 0 else x

def minf(a,b):
    return a if a < b else b

def maxf(a,b):
    return a if a > b else b

def sub(a,b) :
    return (a[0]-b[0], a[1]-b[1])

def cross(a,b):
    return a[0]*b[1] - a[1]*b[0]

def orient(a,b,c):
    return cross(sub(b,a), sub(c,a))

def distanceCarrer(a,b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx*dx + dy*dy

def onSegment(a,b,p,esp = ESP):
    if absf(orient(a,b,p)) > esp: return False
    return (minf(a[0],b[0])-esp <= p[0] <= maxf(a[0],b[0])+esp and minf(a[1],b[1])-esp <= p[1] <= maxf(a[1],b[1])+esp)

def centroid(pts):
    sx = 0.0
    sy = 0.0
    n = len(pts)
    for x, y in pts:
        sx += x
        sy += y
    return ([sx/n,sy/n])

def halfPlane(p, c):
    px, py = p
    cx, cy = c
    if py > cy:
        return 0
    if py < cy:
        return 1
    return 0 if px >= cx else 1


def computeAngle(a,b,c):
    ha = halfPlane(a,c)
    hb = halfPlane(b,c)
    if ha != hb:
        return -1 if ha < hb else 1
    o = orient(c,a,b)
    if o > 0:
        return -1
    if o < 0:
        return 1
    da = distanceCarrer(c,a)
    db = distanceCarrer(c,b)
    if da < db:
        return -1
    if da > db:
        return 1
    return 0
    
def dot (a,b):
    return a[0]*b[0] + a[1]*b[1]

def distancePointSegmentSquared(p,a,b):
    ax, ay = a
    bx, by = b

    px = p[0]
    py = p[1]

    ab = (bx-ax, by-ay)
    ap = (px-ax, py-ay)

    ab_lenCarre = dot(ab,ab)

    if ab_lenCarre <= ESP:
        return distanceCarrer((px,py), a)

    t = dot(ap, ab) / ab_lenCarre
    if t < 0.0:
        return distanceCarrer((px,py), a)
    if t > 1.0:
        return distanceCarrer((px,py), b)

    proj = (ax + t*ab[0], ay + t*ab[1])
    return distanceCarrer((px,py), proj)

def distancePointSegment(p,a,b):
    return distancePointSegmentSquared(p, a, b) ** 0.5

def distancePointePolygon(p, poly):
    n = len(poly)
    best = None
    for i in range(n):
        a = poly[i]
        b = poly[(i+1)%n]
        d2 = distancePointSegmentSquared(p,a,b)
        if best is None or d2 < best:
            best = d2
    return best

def polygonSignedArea(poly):
    a = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i+1) % n]
        a += x1*y2 - x2*y1
    return 0.5 * a

def lineIntersection(p, r, q, s, eps=1e-12):
    def cross2(a, b):
        return a[0]*b[1] - a[1]*b[0]

    rxs = cross2(r, s)

    scale = (r[0]*r[0] + r[1]*r[1])**0.5 * (s[0]*s[0] + s[1]*s[1])**0.5
    if abs(rxs) <= eps * max(1.0, scale):
        return None

    qp = (q[0]-p[0], q[1]-p[1])
    t = cross2(qp, s) / rxs
    return (p[0] + t*r[0], p[1] + t*r[1])

def unitOutwardNormal(a, b, is_ccw, eps=1e-12):
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    l2 = dx*dx + dy*dy
    if l2 < eps:
        return (0.0, 0.0)

    invL = 1.0 / (l2 ** 0.5)
    if is_ccw:
        nx, ny = (dy, -dx)
    else:
        nx, ny = (-dy, dx)
    return (nx*invL, ny*invL)



def segmentsIntersect(a,b,c,d):
    o1 = orient(a,b,c)
    o2 = orient(a,b,d)
    o3 = orient(c,d,a)
    o4 = orient(c,d,b)

    def signe(x):
        if x > ESP : return 1
        if x < -ESP : return -1
        return 0
    
    s1,s2,s3,s4 = signe(o1),signe(o2),signe(o3),signe(o4)

    if s1*s2 < 0 and s3*s4 <0:
        return True
    if s1 == 0 and onSegment(a,b,c): return True
    if s2 == 0 and onSegment(a,b,d): return True
    if s3 == 0 and onSegment(c,d,a): return True
    if s4 == 0 and onSegment(c,d,b): return True
    return False


def leftMostLowest(points):
    s = points[0]
    for p in points[1:]:
        if p[0] < s[0] or (p[0] == s[0] and p[1] < s[1]):
            s = p
    return s

def angleSort(pts):
    pts = list(set(pts))
    c = centroid(pts)

    for i in range(1,len(pts)):
        key = pts[i]
        j = i - 1
        while j >= 0 and computeAngle(key,pts[j],c) < 0:
            pts[j+1] = pts[j]
            j -= 1
        pts[j + 1] = key
    return pts

def pointsInpolygone(pt, polygone):
    n = len(polygone)
    for i in range(n):
        if onSegment(polygone[i], polygone[(i+1)%n], pt):
            return True
    
    x, y, s = pt
    inside = False
    for i in range(n):
        ax, ay = polygone[i]
        bx, by = polygone[(i+1) % n]

        if (ay > y) != (by > y):
            denom = (by-ay)
            if absf(denom) > ESP:
                xInt = ax + (y-ay)*(bx-ax)/denom
                if xInt > x:
                    inside = not inside
    return inside


import math

def _normalize(vx, vy):
    n = math.hypot(vx, vy)
    if n == 0.0:
        return 0.0, 0.0
    return vx / n, vy / n

def _signed_area(poly):
    a = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        a += x1 * y2 - x2 * y1
    return 0.5 * a

def _edge_dir(a, b):
    return _normalize(b[0] - a[0], b[1] - a[1])

def _edge_normal_outward(a, b, poly_is_ccw):
    # For a CCW polygon, outward is the RIGHT normal (dy, -dx).
    # For a CW polygon, outward is the LEFT normal (-dy, dx).
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    if poly_is_ccw:
        nx, ny = (dy, -dx)     # right normal
    else:
        nx, ny = (-dy, dx)     # left normal
    return _normalize(nx, ny)

def _intersect_lines(p1, d1, p2, d2, eps=1e-12):
    x1, y1 = p1; dx1, dy1 = d1
    x2, y2 = p2; dx2, dy2 = d2
    denom = dx1 * dy2 - dy1 * dx2
    if abs(denom) < eps:
        return None
    t = ((x2 - x1) * dy2 - (y2 - y1) * dx2) / denom
    return (x1 + t * dx1, y1 + t * dy1)

def offset_polygon(poly, offset,
                   join_style='miter',   # 'miter', 'bevel', 'round'
                   miter_limit=4.0,
                   arc_segments=8):
    if len(poly) < 3:
        raise ValueError("Polygon must have at least 3 vertices")
    print(offset)
    n = len(poly)
    poly_is_ccw = (_signed_area(poly) > 0.0)

    # If offset is negative, we are offsetting inward; outward normals still OK,
    # but the shift will go inward automatically because offset < 0.
    edge_normals = []
    edge_dirs = []
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        edge_dirs.append(_edge_dir(a, b))
        edge_normals.append(_edge_normal_outward(a, b, poly_is_ccw))

    # Build offset lines for each edge: point = a + normal*offset, dir = edge_dir
    offset_lines = []
    for i in range(n):
        a = poly[i]
        nx, ny = edge_normals[i]
        px = a[0] + nx * offset
        py = a[1] + ny * offset
        offset_lines.append(((px, py), edge_dirs[i]))

    result = []
    eps = 1e-12

    for i in range(n):
        prev_idx = (i - 1) % n
        cur_idx = i

        (p1, d1) = offset_lines[prev_idx]
        (p2, d2) = offset_lines[cur_idx]

        inter = _intersect_lines(p1, d1, p2, d2, eps=eps)

        if inter is None:
            # nearly parallel: fallback shift by average normals
            nx1, ny1 = edge_normals[prev_idx]
            nx2, ny2 = edge_normals[cur_idx]
            ax, ay = _normalize(nx1 + nx2, ny1 + ny2)
            if ax == 0.0 and ay == 0.0:
                ax, ay = nx1, ny1
            result.append((poly[i][0] + ax * offset, poly[i][1] + ay * offset))
            continue

        if join_style == 'miter':
            vx = inter[0] - poly[i][0]
            vy = inter[1] - poly[i][1]
            denom = abs(offset) if abs(offset) > 1e-12 else 1.0
            miter_len = math.hypot(vx, vy) / denom
            if miter_len <= miter_limit:
                result.append(inter)
                continue
            join = 'bevel'
        else:
            join = join_style

        if join == 'bevel':
            nx1, ny1 = edge_normals[prev_idx]
            nx2, ny2 = edge_normals[cur_idx]
            a = poly[i]
            result.append((a[0] + nx1 * offset, a[1] + ny1 * offset))
            result.append((a[0] + nx2 * offset, a[1] + ny2 * offset))

        elif join == 'round':
            # Arc from prev normal direction to cur normal direction, centered at vertex
            nx1, ny1 = edge_normals[prev_idx]
            nx2, ny2 = edge_normals[cur_idx]
            a = poly[i]

            start = math.atan2(ny1, nx1)
            end   = math.atan2(ny2, nx2)

            # We want the arc that goes "around the outside".
            # For CCW polygon & outward offset > 0, that typically means sweeping CW (negative).
            # For inward (offset < 0), reverse.
            sweep_ccw = (offset < 0.0)  # heuristic that works well for typical simple polygons

            def norm_angle(t):
                while t <= -math.pi: t += 2*math.pi
                while t >  math.pi:  t -= 2*math.pi
                return t

            delta = norm_angle(end - start)
            if sweep_ccw and delta < 0:
                delta += 2*math.pi
            if (not sweep_ccw) and delta > 0:
                delta -= 2*math.pi

            r = abs(offset)
            for k in range(arc_segments + 1):
                t = k / float(arc_segments)
                ang = start + t * delta
                result.append((a[0] + math.cos(ang) * r, a[1] + math.sin(ang) * r))

        else:
            result.append(inter)

    # Remove consecutive duplicates
    cleaned = []
    tol = 1e-9
    for p in result:
        if not cleaned:
            cleaned.append(p)
        else:
            if math.hypot(p[0] - cleaned[-1][0], p[1] - cleaned[-1][1]) > tol:
                cleaned.append(p)

    # Ensure not closed twice
    if len(cleaned) > 1 and math.hypot(cleaned[0][0] - cleaned[-1][0], cleaned[0][1] - cleaned[-1][1]) < tol:
        cleaned.pop()

    return cleaned


def remove_isolated(wall, min_neighbors=1):
    w = len(wall)
    h = len(wall[0]) if w else 0
    out = [[0]*h for _ in range(w)]
    for i in range(w):
        for j in range(h):
            if wall[i][j] == 0:
                continue
            cnt = 0
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if di == 0 and dj == 0:
                        continue
                    ni, nj = i+di, j+dj
                    if 0 <= ni < w and 0 <= nj < h and wall[ni][nj] == 1:
                        cnt += 1
            out[i][j] = 1 if cnt >= min_neighbors else 0
    return out

def _neighbors8(i, j):
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di == 0 and dj == 0:
                continue
            yield i + di, j + dj

def extract_components(wall):
    """
    Return list of components, each component is a list of (i,j) cells where wall==1.
    8-connected.
    """
    w = len(wall)
    h = len(wall[0]) if w else 0
    seen = [[0]*h for _ in range(w)]
    comps = []

    for i in range(w):
        for j in range(h):
            if wall[i][j] != 1 or seen[i][j]:
                continue
            # BFS
            q = [(i, j)]
            seen[i][j] = 1
            comp = [(i, j)]
            while q:
                ci, cj = q.pop()
                for ni, nj in _neighbors8(ci, cj):
                    if 0 <= ni < w and 0 <= nj < h and not seen[ni][nj] and wall[ni][nj] == 1:
                        seen[ni][nj] = 1
                        q.append((ni, nj))
                        comp.append((ni, nj))
            comps.append(comp)
    return comps

def wall_from_component(wall, comp_cells):
    w = len(wall)
    h = len(wall[0]) if w else 0
    out = [[0]*h for _ in range(w)]
    for i, j in comp_cells:
        out[i][j] = 1
    return out






