





import re
from typing import List, Tuple, Dict
import sys
from pathlib import Path
import mathcustom
import matplotlib.pyplot as plt
import contourTrace
import alphashape

espacementInterligne = 20
espacementTrou = 12
offSetContour = 5
DELAI_ANIMATION = 0.05
DELAI_ANIMATION_OFFSET = 0.05
def parse_datapoints(path: str) -> List[Dict]:
    points = []
    coord_re = re.compile(r"^\s*([-+]?\d+(?:\.\d+)?)\s+([-+]?\d+(?:\.\d+)?)\s+([-+]?\d+(?:\.\d+)?)\s+(\S+)")
    #
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            m = coord_re.match(ln)
            if not m:
                continue
            x, y, z, id_str = m.group(1), m.group(2), m.group(3), m.group(4).strip()
            try:
                xf = float(x)
                yf = float(y)
                zf = float(z)
            except ValueError:
                continue
            points.append({"x": xf, "y": yf, "z": zf, "id": id_str, "vec": (xf, yf, zf)})
    return points

def generateGrid(minX,maxX,minY,maxY,espacementInterligne):

    grid = []

    x = minX
    while x <= maxX:
        y = minY
        while y <= maxY:
            #0 cest le state du node, 0 il est pas accessible, 1 il est accessible.
            grid.append([x,y,0])
            y += espacementInterligne
        x += espacementInterligne
    return grid


def cheminSerpentinNodes(grid, espacementI=espacementInterligne, tol=1e-3, coller_horiz=False):
    xs = []
    for i in range(len(grid)):
        x = grid[i][0]
        found = False
        for j in range(len(xs)):
            if mathcustom.absf(xs[j] - x) <= tol:
                found = True
                break
        if not found:
            xs.append(x)
    for i in range(1, len(xs)):
        key = xs[i]
        j = i - 1
        while j >= 0 and xs[j] > key:
            xs[j+1] = xs[j]
            j -= 1
        xs[j+1] = key
    ordered = []
    go_up = True

    for xi in range(len(xs)):
        xcol = xs[xi]
        col = []
        for k in range(len(grid)):
            x, y, state = grid[k]
            if mathcustom.absf(x - xcol) <= tol:
                col.append([x, y, state])
        for i in range(1, len(col)):
            key = col[i]
            j = i - 1
            while j >= 0 and col[j][1] > key[1]:
                col[j+1] = col[j]
                j -= 1
            col[j+1] = key

        if not go_up:
            i = 0
            j = len(col) - 1
            while i < j:
                tmp = col[i]
                col[i] = col[j]
                col[j] = tmp
                i += 1
                j -= 1

        for node in col:
            ordered.append(node)

        go_up = not go_up

    path = []
    n = len(ordered)
    if n == 0:
        return path

    for i in range(n):
        x, y, s = ordered[i]

        if i == n - 1:
            gun = 0  
        else:
            x2, y2, s2 = ordered[i+1]

            gun = 1 if (s == 1 and s2 == 1) else 0

            if (not coller_horiz) and (mathcustom.absf(x2 - x) > tol):
                gun = 0

        path.append([x, y, gun])

    return path



if __name__ == "__main__":
 
    
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("Dataim3.dt")
    if not p.exists():
        print(f"File not found: {p}")
        sys.exit(2)

    pts = parse_datapoints(str(p))
    
    groups = {}

    for p in pts:
        pId = p["id"]

        if pId not in groups:
            groups[pId] = []
        groups[pId].append((p["x"], p["y"]))
            
    #for i in blobs:
    #    print(i["vec"], i["id"])

    edgeMaxX = float("-inf")
    edgeMinX = float("inf")

    edgeMaxY = float("-inf")
    edgeMinY = float("inf")

    
    for x, y in groups["Edge"]:
        edgeMaxX = mathcustom.maxf(x, edgeMaxX)
        edgeMinX = mathcustom.minf(x, edgeMinX)
        edgeMaxY = mathcustom.maxf(y,edgeMaxY)
        edgeMinY = mathcustom.minf(y, edgeMinY)

    grid = generateGrid(edgeMinX,edgeMaxX,edgeMinY,edgeMaxY,espacementInterligne)

    groupsOrdererd = {}

    for gid, pts2d in groups.items():
        if gid == "Edge":
            a = alphashape.alpha_from_radii_percentile(pts2d,percentile=70)    
            blob = alphashape.alpha_shape_polygon(pts2d,a)
            #blob = contourTrace.clean_polygon(blob, eps_simplify=2)
    
        else:
            blob = alphashape.alpha_shape_polygon(pts2d,100)
            blob = contourTrace.clean_polygon(blob, eps_simplify=3)
    
        print(gid)
        print( '\n')
        print(blob)
        print( '\n')
        if gid not in groupsOrdererd:
            groupsOrdererd[gid] = []
    
        groupsOrdererd[gid] = blob

    for pts in grid:
        if mathcustom.pointsInpolygone(pts, groupsOrdererd["Edge"]):
            pts[2] = 1
        if(mathcustom.distancePointePolygon(pts,groupsOrdererd["Edge"]) < espacementTrou**2):
            pts[2] = 0

    


    for pts in grid:
        if pts[2]:
            for gid in groupsOrdererd:
                if gid != "Edge":
                    if mathcustom.pointsInpolygone(pts,groupsOrdererd[gid]) or (mathcustom.distancePointePolygon(pts,groupsOrdererd[gid]) < espacementTrou**2 ):
                        pts[2] = 0
                        break


    plt.figure()

    for gid, pts in groupsOrdererd.items():
        xs = [x for x, y in pts]
        ys = [y for x, y in pts]
        plt.plot(xs, ys, marker='o', markersize=3, linewidth=1, label=gid)
        #plt.scatter(xs, ys, label=gid, s = 5)


    x_good = []
    y_good = []
    for pts in grid:
        xs = pts[0]
        ys = pts[1]
        if pts[2] == 1:
            x_good.append(pts[0])
            y_good.append(pts[1])     


    path = cheminSerpentinNodes(grid)

    blobOffset = {}

    for gid, pts2d in groupsOrdererd.items():
        if gid == "Edge":
            blobOffset["Edge"] = []
            ptsoffset = mathcustom.offset_polygon(groupsOrdererd["Edge"],-offSetContour)
            blobOffset["Edge"] = ptsoffset
        else :
            blobOffset[gid] = []
            ptsoffset = mathcustom.offset_polygon(groupsOrdererd[gid],offSetContour)
            blobOffset[gid] = ptsoffset

    



    



    for pts in grid:
        if(mathcustom.distancePointePolygon(pts,blobOffset["Edge"]) < espacementTrou**2):
            pts[2] = 0





    plt.axis("equal")
    plt.legend()
    plt.show(block=False)

 

    for gid, pts2d in blobOffset.items():
        if gid != "Edge":
            n = len(pts2d)

            for i in range(1, n+1):
                x0, y0 = pts2d[i-1]
                x1, y1 = pts2d[i % n]

                plt.plot([x0, x1], [y0, y1], 'g-', linewidth=2)
                plt.pause(DELAI_ANIMATION_OFFSET)

    for i in range(1, len(path)):
        x0, y0, s0 = path[i-1]
        x1, y1, s1 = path[i]
        if s0 == 1:
            plt.plot([x0, x1], [y0, y1], 'g-', linewidth=2)
            plt.pause(DELAI_ANIMATION)
        else:
            plt.plot([x0, x1], [y0, y1], 'k--', linewidth=1)
            plt.pause(DELAI_ANIMATION)
    plt.show()




    



    




