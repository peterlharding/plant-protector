#!/usr/bin/env python3
"""Generate a cylindrical hexagonal-mesh plant guard as a binary STL.

Standard library only. All dimensions in mm.
Hexagons are oriented point-up: strands are either vertical or sloping, with
no horizontal ones. --slope sets how steep the sloping strands are, measured
from horizontal: 30 is a regular hexagon, 45 is slightly taller and prints
more easily without supports.

    python hex_guard_vertical.py
    python hex_guard_vertical.py --slope 30 --columns 60 -o fine.stl
"""
import argparse
import math
import struct


def build(diameter, height, strand, columns, rim, base, slope):
    if columns < 6:
        raise SystemExit("--columns must be 6 or more")
    r_out, r_in = diameter / 2, diameter / 2 - strand
    r_mid = (r_out + r_in) / 2
    width = 2 * math.pi * r_mid / columns            # hexagon spacing
    pitch = width / 2                                # alternate rows offset
    half_w = (width - strand) / 2                    # opening half-width
    tan = math.tan(math.radians(slope))
    vert = strand / math.cos(math.radians(slope))    # strand, measured in z
    rise = pitch * tan
    lo, hi = base, height - rim
    # Whole rows only: fit them by adjusting the vertical strand length.
    rows = max(1, round((hi - lo + vert - rise) / (width * math.sqrt(3) / 2)))
    upright = (hi - lo + vert - (rows + 1) * rise) / rows
    row = upright + rise
    apex = upright / 2 + rise - vert / 2             # opening half-height
    if half_w <= 0 or apex - half_w * tan <= 0:
        raise SystemExit("these settings leave no room for the openings")
    ncols = 2 * columns                              # even/odd half-columns

    def gaps(col, dx):
        """Open z-intervals of a half-column at distance dx from its centre."""
        dx = abs(dx)
        if dx > half_w + 1e-7:
            return []
        h = apex - dx * tan
        return [(round(lo + apex + k * row - h, 6),
                 round(lo + apex + k * row + h, 6))
                for k in range(col % 2, rows, 2)]

    # Slice the circumference at every hexagon corner, plus extra slices so
    # the cylinder is smooth. (x is measured along the mid-radius.)
    base = sorted({round(v, 9) for v in
                   [0, pitch - half_w, half_w, pitch]})
    cuts = []
    for a, b in zip(base, base[1:]):
        n = max(1, math.ceil((b - a) / 1.5))
        cuts += [a + (b - a) * i / n for i in range(n)]
    per_col = len(cuts)
    total = per_col * ncols

    def x_of(i):
        return (i // per_col) * pitch + cuts[i % per_col]

    # Points on each slice line: every edge of every opening crossing it.
    def cols_at(i):
        c = i // per_col
        return [(c, cuts[i % per_col]),
                ((c + 1) % ncols, pitch - cuts[i % per_col])]

    line_pts = []
    for i in range(total):
        pts = {0.0, float(height)}
        for c, dx in cols_at(i):
            for a, b in gaps(c, dx):
                pts.update((a, b))
        line_pts.append(sorted(pts))

    trig = [(math.cos(x_of(i) / r_mid), math.sin(x_of(i) / r_mid))
            for i in range(total)]

    def P(i, z, r):
        c, s = trig[i % total]
        return (r * c, r * s, z)

    tris = []

    def tri(a, b, c):
        if a != b and b != c and a != c:
            tris.append((a, b, c))

    for i in range(total):
        j = (i + 1) % total
        c = i // per_col
        dx0 = cuts[i % per_col]
        dx1 = cuts[i % per_col + 1] if i % per_col + 1 < per_col else pitch
        holes = []
        for col, d0, d1 in ((c, dx0, dx1),
                            ((c + 1) % ncols, pitch - dx0, pitch - dx1)):
            g0, g1 = gaps(col, d0), gaps(col, d1)
            if g0 and g1:
                holes += [(a0, b0, a1, b1)
                          for (a0, b0), (a1, b1) in zip(g0, g1)
                          if b0 - a0 > 1e-6 or b1 - a1 > 1e-6]
        holes.sort(key=lambda h: h[0] + h[1] + h[2] + h[3])
        # Solid patches lie between consecutive openings.
        low = [(0.0, 0.0)] + [(h[1], h[3]) for h in holes]
        high = [(h[0], h[2]) for h in holes] + [(float(height),) * 2]
        for (l0, l1), (h0, h1) in zip(low, high):
            L = [z for z in line_pts[i] if l0 <= z <= h0]
            R = [z for z in line_pts[j] if l1 <= z <= h1]
            p = q = 0
            while p < len(L) - 1 or q < len(R) - 1:
                if q == len(R) - 1 or (p < len(L) - 1 and L[p + 1] <= R[q + 1]):
                    t = ((i, L[p]), (j, R[q]), (i, L[p + 1]))
                    p += 1
                else:
                    t = ((i, L[p]), (j, R[q]), (j, R[q + 1]))
                    q += 1
                o = [P(k, z, r_out) for k, z in t]
                n = [P(k, z, r_in) for k, z in t]
                tri(o[0], o[1], o[2])
                tri(n[0], n[2], n[1])
            # Edge walls (through the wall thickness), bottom then top.
            a, b = P(i, l0, r_out), P(j, l1, r_out)
            d, e = P(i, l0, r_in), P(j, l1, r_in)
            tri(a, d, e)
            tri(a, e, b)
            a, b = P(i, h0, r_out), P(j, h1, r_out)
            d, e = P(i, h0, r_in), P(j, h1, r_in)
            tri(a, e, d)
            tri(a, b, e)
        # Walls on the upright sides of openings that end at this slice.
        right = abs(dx0 - half_w) < 1e-7             # solid begins to the right
        left = abs(pitch - dx0 - half_w) < 1e-7      # opening begins here
        for flag, col in ((right, c), (left, (c + 1) % ncols)):
            if not flag:
                continue
            for z0, z1 in gaps(col, half_w):
                a, b = P(i, z0, r_out), P(i, z1, r_out)
                d, e = P(i, z0, r_in), P(i, z1, r_in)
                if flag is right and col == c:
                    tri(a, b, e)
                    tri(a, e, d)
                else:
                    tri(a, e, b)
                    tri(a, d, e)
    return tris, 2 * half_w, rows


def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"hex mesh plant guard, mm".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u = [b[k] - a[k] for k in range(3)]
            v = [c[k] - a[k] for k in range(3)]
            n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                 u[0] * v[1] - u[1] * v[0])
            m = math.sqrt(sum(k * k for k in n)) or 1.0
            f.write(struct.pack("<12fH", *(k / m for k in n), *a, *b, *c, 0))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--diameter", type=float, default=240, help="outside")
    ap.add_argument("--height", type=float, default=240)
    ap.add_argument("--strand", type=float, default=2.5,
                    help="strand width and wall thickness")
    ap.add_argument("--columns", type=int, default=42,
                    help="hexagons around; more = smaller holes")
    ap.add_argument("--rim", type=float, default=4, help="solid rim height at the top")
    ap.add_argument("--base", type=float, default=20,
                    help="solid band height at the bottom, to bury")
    ap.add_argument("--slope", type=float, default=45,
                    help="sloping strands, degrees from horizontal")
    ap.add_argument("-o", "--output", default="hex_guard_240x240_vertical_45deg_base20.stl")
    a = ap.parse_args()
    tris, opening, rows = build(a.diameter, a.height, a.strand,
                                a.columns, a.rim, a.base, a.slope)
    write_stl(a.output, tris)
    vol = sum(p[0] * (q[1] * r[2] - q[2] * r[1])
              - p[1] * (q[0] * r[2] - q[2] * r[0])
              + p[2] * (q[0] * r[1] - q[1] * r[0]) for p, q, r in tris) / 6000
    print(f"{a.output}: {len(tris)} triangles, {a.columns} columns x {rows} "
          f"rows, openings {opening:.1f} mm wide, {vol:.0f} cm3 "
          f"(~{vol * 1.27:.0f} g solid PETG)")
