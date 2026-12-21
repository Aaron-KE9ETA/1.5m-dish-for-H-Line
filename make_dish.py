#!/usr/bin/env python3
"""
Parametric 1.5 m parabolic mesh-dish skeleton for a 21 cm (1420 MHz) hydrogen-line telescope.

Generates printable STL parts sized for an Anycubic Kobra 3 (250 x 250 x 260 mm bed),
plus a full assembly preview STL and a parts summary.

Design overview
  * N radial C-channel ribs whose top edge is the exact parabola z = r^2 / (4 f).
    Each rib is cut into segments that fit the bed and joined with curved splice plates.
  * A central hub with clamping slots for the rib roots and an M8 bolt pattern for the mount.
  * Three surface hoops of 1/2" PEX (15.9 mm OD) snapped into notches at the rib tops.
    The hoops are horizontal circles, so they lie exactly on the paraboloid and hold the
    mesh round between ribs.
  * Quadpod feed support: four 1/2" EMT conduit struts from rim brackets to a collar
    that slides on the feed can (adjust focus by sliding, then lock with set screws).

Coordinates: world z is the dish axis, vertex at the origin, focus at (0, 0, F). All mm.
Requires: pip install manifold3d trimesh numpy
Usage:    python3 make_dish.py [output_dir]
"""
import json
import math
import os
import sys

import numpy as np
import trimesh
from manifold3d import CrossSection, Manifold

# ----------------------------------------------------------------------------- parameters
D = 1500.0             # dish aperture diameter
F_OVER_D = 0.40        # focal ratio (good match for a #10-can feed)
F = F_OVER_D * D       # focal length = 600 mm
N_RIBS = 12

BED = float(os.environ.get("BED", 410.0))  # usable bed: Kobra 3 Max is 420 x 420 x 500 (5 mm margin). Use BED=240 for a Kobra 3.

R_TIP = D / 2 + 5      # rib extends 5 mm past the mesh edge
R_ROOT = 52.0          # rib inner end (inside hub)
ROOT_T = 12.7          # rib root thickness where it sits in the hub slot (1/2 inch)
R_ROOT_END = 118.0     # root block runs from R_ROOT to here
FIT = 1.0              # total clearance between mating printed parts
R_FLANGE_START = 104.0 # flanges stop here so the web can enter the hub slot

WEB_T = 5.0            # web thickness (print height of web)
FLANGE_T = 12.0        # flange thickness incl. web (print height at flanges)
RIB_DEPTH = 55.0       # rib depth measured along the surface normal
BAND = 9.0             # flange width (in the rib plane)

PEX_OD = 15.9          # 1/2" PEX tubing OD
HOOP_R = [330.0, 540.0, 735.0]

EMT_OD = 17.9          # 1/2" EMT conduit OD
CAN_OD = 157.5         # #10 can OD (measure yours; collar bore = CAN_OD + 0.8)
FEED_APERTURE_Z = F    # nominal can mouth height (fine-tune by sliding the collar)
COLLAR_H = 40.0
COLLAR_WALL = 6.0

M4 = 4.4               # clearance holes
M5 = 5.4
M8 = 8.6
TIE = 4.2              # zip-tie holes
SEG = 96               # circle resolution

WEB_MID = 0.5 * WEB_T  # world: web centred on the rib plane, flat side at w = -2.5


# ----------------------------------------------------------------------------- geometry helpers
def z_surf(r):
    return r * r / (4 * F)


def n_up(r):
    """Unit normal of the parabola (pointing into the dish) in the (r, z) plane."""
    v = np.array([-r / (2 * F), 1.0])
    return v / np.linalg.norm(v)


def t_out(r):
    v = np.array([1.0, r / (2 * F)])
    return v / np.linalg.norm(v)


def pt(r, d):
    """Point at depth d below the surface (along the normal) above radius r."""
    return np.array([r, z_surf(r)]) - d * n_up(r)


def arc_len(r):
    a = 1 / (2 * F)
    # integral of sqrt(1 + (a r)^2) dr from 0..r
    u = a * r
    return (u * math.sqrt(1 + u * u) + math.asinh(u)) / (2 * a)


def r_at_arc(s):
    lo, hi = 0.0, 2000.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if arc_len(mid) < s:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def band_poly(r0, r1, d0, d1, n=60):
    rs = np.linspace(r0, r1, n)
    top = [pt(r, d0) for r in rs]
    bot = [pt(r, d1) for r in rs[::-1]]
    return np.array(top + bot)


def cs(poly):
    p = np.asarray(poly, dtype=float)
    # ensure CCW
    area = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
    if area < 0:
        p = p[::-1]
    return CrossSection([p.tolist()])


def circle(c, d):
    return CrossSection.circle(d / 2, SEG).translate((float(c[0]), float(c[1])))


def union_cs(items):
    out = None
    for it in items:
        out = it if out is None else out + it
    return out if out is not None else CrossSection()


def cyl_between(p0, p1, r, seg=SEG):
    """Cylinder of radius r from 3D point p0 to p1."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    d = p1 - p0
    L = float(np.linalg.norm(d))
    z = d / L
    x = np.cross([0, 0, 1.0], z) if abs(z[2]) < 0.99 else np.array([1.0, 0, 0])
    x = x / np.linalg.norm(x)
    y = np.cross(z, x)
    M = np.column_stack([x, y, z, p0])
    return Manifold.cylinder(L, r, r, seg).transform(M.tolist())


def to_trimesh(m):
    mesh = m.to_mesh()
    return trimesh.Trimesh(vertices=np.asarray(mesh.vert_properties)[:, :3],
                           faces=np.asarray(mesh.tri_verts), process=False)


def bbox(m):
    b = m.bounding_box()
    return np.array(b[3:]) - np.array(b[:3])


# ----------------------------------------------------------------------------- rib layout
JOINTS_FIXED = {410.0: [415.5]}   # v2 joint kept so v2 rib_seg2 / splice prints stay valid


def plan_joints():
    """Choose segment break radii so every segment fits the bed and no joint sits on a hoop."""
    if BED in JOINTS_FIXED:
        return [R_ROOT] + JOINTS_FIXED[BED] + [R_TIP]
    s0, s1 = arc_len(R_ROOT), arc_len(R_TIP)
    for nseg in range(2, 12):
        L = (s1 - s0) / nseg
        cuts = [r_at_arc(s0 + L * i) for i in range(1, nseg)]
        # nudge joints away from hoop notches and the hub
        ok_cuts = []
        for c in cuts:
            for h in HOOP_R:
                if abs(c - h) < 60:
                    c = h - 60 if c < h else h + 60
            ok_cuts.append(max(c, R_FLANGE_START + 60))
        edges = [R_ROOT] + ok_cuts + [R_TIP]
        fits = True
        for a, b in zip(edges[:-1], edges[1:]):
            m = rib_segment_2d(a, b, edges)[0]
            if seg_extent(m) > BED:
                fits = False
                break
        if fits:
            return edges
    raise RuntimeError("no rib split fits the bed")


def seg_extent(poly_pts):
    """Largest side of the minimal axis-aligned box over rotations (2D)."""
    p = poly_pts
    best = 1e9
    for ang in np.linspace(0, math.pi, 181):
        c, s = math.cos(ang), math.sin(ang)
        q = p @ np.array([[c, -s], [s, c]])
        ext = q.max(0) - q.min(0)
        best = min(best, max(ext))
    return best


def rib_segment_2d(ra, rb, edges):
    outline = band_poly(ra, rb, 0, RIB_DEPTH)
    return outline, None


def joint_holes(rj):
    """Bolt hole centres around a joint at radius rj (two each side)."""
    sj = arc_len(rj)
    pts = []
    for ds, d in [(-38, 35), (-16, 20), (16, 20), (38, 35)]:
        r = r_at_arc(sj + ds)
        pts.append(pt(r, d))
    return pts


def hub_holes():
    return [np.array([62.0, -22.0]), np.array([86.0, -40.0])]


def tip_holes():
    st = arc_len(R_TIP)
    return [pt(r_at_arc(st - 18), 32), pt(r_at_arc(st - 52), 32)]


def rib_holes(edges):
    """All through-holes in the rib profile (2D CrossSection) plus hoop notches."""
    joints = edges[1:-1]
    items = []
    # bolt holes
    for rj in joints:
        items += [circle(p, M4) for p in joint_holes(rj)]
    items += [circle(p, M5) for p in hub_holes()]
    items += [circle(p, M5) for p in tip_holes()]
    # hoop notches: circle whose top is flush with the surface + open slot to the top
    for h in HOOP_R:
        c = pt(h, PEX_OD / 2)
        nrm = n_up(h)
        tng = t_out(h)
        w = PEX_OD / 2 + 0.25
        slot = [c - tng * w, c + tng * w, c + tng * w + nrm * 20, c - tng * w + nrm * 20]
        items.append(circle(c, PEX_OD + 0.5))
        items.append(cs(slot))
    # zip-tie holes just under the top flange, every ~50 mm, skipping notches/joints
    s_start, s_end = arc_len(R_FLANGE_START + 10), arc_len(R_TIP - 8)
    s = s_start
    while s < s_end:
        r = r_at_arc(s)
        if all(abs(r - h) > 14 for h in HOOP_R) and all(abs(arc_len(r) - arc_len(j)) > 48 for j in joints):
            items.append(circle(pt(r, BAND + 3.5), TIE))
        s += 50
    for h in HOOP_R:  # ties beside each hoop to lash the hoop down
        for ds in (-15, 15):
            r = r_at_arc(arc_len(h) + ds)
            if r < R_TIP - 4:
                items.append(circle(pt(r, BAND + 3.5), TIE))
    # lightening holes in the web
    dmid = 0.5 * RIB_DEPTH
    dia = RIB_DEPTH - 2 * BAND - 2 * 7.5
    s = arc_len(R_FLANGE_START + 25)
    s_end = arc_len(R_TIP) - 75
    while s < s_end:
        r = r_at_arc(s)
        clear = (all(abs(arc_len(r) - arc_len(h)) > dia / 2 + 16 for h in HOOP_R)
                 and all(abs(arc_len(r) - arc_len(j)) > 48 + dia / 2 for j in joints))
        if clear:
            items.append(circle(pt(r, dmid), dia))
            s += dia + 10
        else:
            s += 4
    return union_cs(items)


def rib_parts(edges):
    """Return list of (name, Manifold in rib frame) for each segment.

    Rib frame: X = radius, Y = world z, Z = thickness (flat side at Z = 0)."""
    holes = rib_holes(edges)
    parts = []
    for i, (ra, rb) in enumerate(zip(edges[:-1], edges[1:])):
        web = cs(band_poly(ra, rb, 0, RIB_DEPTH)) - holes
        solid = Manifold.extrude(web, WEB_T)
        fa = max(ra, R_FLANGE_START)
        if rb > fa:
            fl = (cs(band_poly(fa, rb, 0, BAND)) + cs(band_poly(fa, rb, RIB_DEPTH - BAND, RIB_DEPTH))) - holes
            solid = solid + Manifold.extrude(fl, FLANGE_T)
        if ra < R_ROOT_END:
            root = cs(band_poly(ra, min(rb, R_ROOT_END), 0, RIB_DEPTH)) - holes
            solid = solid + Manifold.extrude(root, ROOT_T)
        parts.append((f"rib_seg{i + 1}", solid))
    return parts


def splice_plates(edges):
    """Curved splice plates per joint: outer (flat side, full depth) and inner (between flanges)."""
    out = []
    for j, rj in enumerate(edges[1:-1]):
        sj = arc_len(rj)
        ra, rb = r_at_arc(sj - 48), r_at_arc(sj + 48)
        holes = union_cs([circle(p, M4) for p in joint_holes(rj)])
        outer = cs(band_poly(ra, rb, 1.0, RIB_DEPTH - 1.0)) - holes
        inner = cs(band_poly(ra, rb, BAND + 0.6, RIB_DEPTH - BAND - 0.6)) - holes  # 1.2 mm total fit
        out.append((f"splice_outer_j{j + 1}", Manifold.extrude(outer, 4.0)))
        out.append((f"splice_inner_j{j + 1}", Manifold.extrude(inner, FLANGE_T - WEB_T - 0.5)))
    return out


# ----------------------------------------------------------------------------- hub
HUB_R = 100.0
HUB_TOP = -3.0
HUB_FLOOR = -RIB_DEPTH - 0.8
HUB_BASE_T = 6.0
CHEEK = 5.0
SLOT = ROOT_T + FIT     # 13.7 mm slot for the 12.7 mm rib root
SLOT_Y = ROOT_T / 2 - WEB_MID   # slot centre offset so it is centred on the root block


def hub():
    z0 = HUB_FLOOR - HUB_BASE_T
    base = Manifold.cylinder(HUB_BASE_T, HUB_R, HUB_R, SEG * 2).translate((0, 0, z0))
    h = HUB_TOP - HUB_FLOOR
    ring_out = Manifold.cylinder(h, HUB_R, HUB_R, SEG * 2) - Manifold.cylinder(h, HUB_R - 6, HUB_R - 6, SEG * 2)
    ring_in = Manifold.cylinder(h, 46, 46, SEG) - Manifold.cylinder(h, 38, 38, SEG)
    body = base + (ring_out + ring_in).translate((0, 0, HUB_FLOOR))
    for k in range(N_RIBS):
        th = 360.0 * k / N_RIBS
        cheek = Manifold.cube((HUB_R - 40, SLOT + 2 * CHEEK, h)).translate((40, SLOT_Y - (SLOT + 2 * CHEEK) / 2, HUB_FLOOR))
        body = body + cheek.rotate((0, 0, th))
    body = body ^ Manifold.cylinder(500, HUB_R, HUB_R, SEG * 2).translate((0, 0, -250))
    cut = Manifold.cylinder(100, 20, 20, SEG).translate((0, 0, z0 - 10))  # cable hole
    for k in range(N_RIBS):
        th = 360.0 * k / N_RIBS
        slot = Manifold.cube((HUB_R - 48 + 5, SLOT, 100)).translate((R_ROOT - FIT, SLOT_Y - SLOT / 2, HUB_FLOOR))
        bolts = None
        for p in hub_holes():
            b = Manifold.cylinder(60, M5 / 2, M5 / 2, SEG).rotate((90, 0, 0)).translate((p[0], 30, p[1]))
            bolts = b if bolts is None else bolts + b
        cut = cut + (slot + bolts).rotate((0, 0, th))
    # 4 x M8 mount holes, each centred in its triangular pocket between two cheeks
    mr, mth, _ = hub_mount_point()
    for k in range(4):
        th = math.radians(mth + 90 * k)
        cut = cut + Manifold.cylinder(40, M8 / 2, M8 / 2, SEG).translate((mr * math.cos(th), mr * math.sin(th), z0 - 10))
    return body - cut  # world frame


def hub_mount_point():
    """Centre of the largest circle that fits in the pocket between cheek 0 and cheek 1
    (bounded by the two cheeks, the inner ring r = 46 and the outer ring r = HUB_R - 6).
    Returns (radius, angle_deg, clearance_radius)."""
    half = (SLOT + 2 * CHEEK) / 2
    y_hi, y_lo = SLOT_Y + half, SLOT_Y - half
    a = 2 * math.pi / N_RIBS
    xs, ys = np.meshgrid(np.linspace(0, HUB_R, 801), np.linspace(0, HUB_R, 801))
    r = np.hypot(xs, ys)
    y1 = -xs * math.sin(a) + ys * math.cos(a)          # y in the next cheek's frame
    dist = np.minimum.reduce([ys - y_hi, y_lo - y1, r - 46, (HUB_R - 6) - r])
    i = np.unravel_index(np.argmax(dist), dist.shape)
    x, y = xs[i], ys[i]
    return float(math.hypot(x, y)), float(math.degrees(math.atan2(y, x))), float(dist[i])


# ----------------------------------------------------------------------------- rim strut bracket
SOCK_ID = EMT_OD + 0.5   # metal tube in printed socket
SOCK_OD = SOCK_ID + 8.0
SOCK_LEN = 50.0
BR_T = 6.0
STRUT_W = -(WEB_MID + BR_T + SOCK_OD / 2 - 1.0)   # lateral offset of strut axis from rib plane
COLLAR_Z = FEED_APERTURE_Z + 20 + COLLAR_H / 2       # collar centre (bottom edge 20 mm above can mouth)
COLLAR_IR = (CAN_OD + 0.8) / 2   # metal can in printed collar
COLLAR_OR = COLLAR_IR + COLLAR_WALL


def bracket_socket_point():
    """Socket outer-end centre in the rib (r, z) plane: just beyond the rib tip."""
    tip = np.array([R_TIP, z_surf(R_TIP)])
    return tip + t_out(R_TIP) * 30 - n_up(R_TIP) * 4


def collar_socket_point():
    """Strut end at the collar in the rib (r, z) plane."""
    return np.array([COLLAR_OR + 14, COLLAR_Z - COLLAR_H / 2 + SOCK_OD / 2 - 2])


def strut_geometry():
    a = bracket_socket_point()
    b = collar_socket_point()
    lat = STRUT_W
    # strut is in a plane parallel to the rib plane offset by `lat`; collar socket radial position
    # measured in the same rib frame, so the strut axis is the line a->b in that plane.
    d = b - a
    L = float(np.linalg.norm(d))
    return a, b, d / L, L


def bracket():
    """Rim bracket in rib frame (X = r, Y = z, Z = offset from the rib's flat side)."""
    a, b, u, L = strut_geometry()
    st = arc_len(R_TIP)
    plate_poly = band_poly(r_at_arc(st - 70), R_TIP, 5, RIB_DEPTH - 3)
    ext = [pt(R_TIP, 5), pt(R_TIP, RIB_DEPTH - 3)]
    t = t_out(R_TIP)
    ext_poly = [ext[0], ext[1], ext[1] + t * 34, ext[0] + t * 34]
    holes = union_cs([circle(p, M5) for p in tip_holes()])
    plate = Manifold.extrude((cs(plate_poly) + cs(ext_poly)) - holes, BR_T)
    zc = BR_T + SOCK_OD / 2 - 1.0
    A = np.array([a[0], a[1], zc])
    U = np.array([u[0], u[1], 0.0])
    cyl = cyl_between(A, A + U * SOCK_LEN, SOCK_OD / 2)
    pad = Manifold.extrude(cs([ext[0] + t * 4, ext[1] + t * 4, ext[1] + t * 34, ext[0] + t * 34]), BR_T)
    fill = Manifold.batch_hull([cyl, pad])
    bore = cyl_between(A + U * 5, A + U * (SOCK_LEN + 20), SOCK_ID / 2)
    drain = cyl_between(A - U * 5, A + U * 6, 3.0)
    return (plate + fill) - bore - drain - Manifold.extrude(holes, 80).translate((0, 0, -5))


# ----------------------------------------------------------------------------- feed collar
LUG_T = 10.0           # collar lug thickness (centred on the rib plane)
LUG_LEN = 30.0         # radial length of lug beyond the ring


def collar_lug_holes():
    """Bolt hole centres (r, z) shared by collar lugs and the strut sockets."""
    z0 = COLLAR_Z - COLLAR_H / 2
    rr = COLLAR_OR + LUG_LEN / 2 + 1
    return [np.array([rr, z0 + 10]), np.array([rr, z0 + COLLAR_H - 10])]


def collar():
    """Feed collar ring with 4 lugs, world frame. Slides on the can; locked by 8 set screws."""
    z0 = COLLAR_Z - COLLAR_H / 2
    can = Manifold.cylinder(COLLAR_H + 2, COLLAR_IR, COLLAR_IR, SEG * 2).translate((0, 0, z0 - 1))
    body = Manifold.cylinder(COLLAR_H, COLLAR_OR, COLLAR_OR, SEG * 2).translate((0, 0, z0))
    for k in range(4):
        lug = Manifold.cube((LUG_LEN + 4, LUG_T, COLLAR_H)).translate((COLLAR_OR - 4, -LUG_T / 2, z0))
        for p in collar_lug_holes():
            lug = lug - cyl_between((p[0], -20, p[1]), (p[0], 20, p[1]), M5 / 2)
        body = body + lug.rotate((0, 0, 90 * k))
    body = body - can
    for k in range(4):
        th = math.radians(90 * k + 45)
        for zz in (z0 + 10, z0 + COLLAR_H - 10):
            p0 = np.array([(COLLAR_IR - 5) * math.cos(th), (COLLAR_IR - 5) * math.sin(th), zz])
            p1 = np.array([(COLLAR_OR + 5) * math.cos(th), (COLLAR_OR + 5) * math.sin(th), zz])
            body = body - cyl_between(p0, p1, 2.15)
    return body


def collar_socket():
    """Strut socket that bolts to a collar lug. Built in the rib frame like the rim bracket:
    X = r, Y = world z, Z = offset from the lug face (lug face at world y = -LUG_T/2)."""
    a, b, u, L = strut_geometry()
    z0 = COLLAR_Z - COLLAR_H / 2
    tab2d = cs([[COLLAR_OR + 1, z0], [COLLAR_OR + LUG_LEN, z0],
                [COLLAR_OR + LUG_LEN, z0 + COLLAR_H], [COLLAR_OR + 1, z0 + COLLAR_H]])
    holes = union_cs([circle(p, M5) for p in collar_lug_holes()])
    tab = Manifold.extrude(tab2d - holes, BR_T)
    zc = BR_T + SOCK_OD / 2 - 1.0
    B = np.array([b[0], b[1], zc])
    U = np.array([u[0], u[1], 0.0])           # rim -> collar
    cyl = cyl_between(B - U * SOCK_LEN, B, SOCK_OD / 2)
    pad = Manifold.extrude(cs([[b[0] - 8, z0], [COLLAR_OR + LUG_LEN, z0],
                               [COLLAR_OR + LUG_LEN, z0 + COLLAR_H], [b[0] - 8, z0 + COLLAR_H]]), BR_T)
    fill = Manifold.batch_hull([cyl, pad])
    bore = cyl_between(B - U * (SOCK_LEN + 20), B - U * 5, SOCK_ID / 2)
    drain = cyl_between(B - U * 6, B + U * 5, 3.0)
    return (tab + fill) - bore - drain - Manifold.extrude(holes, 80).translate((0, 0, -5))


# ----------------------------------------------------------------------------- world placement
def rib_to_world(m, theta_deg):
    """Rib frame (X=r, Y=z, Z=thickness, flat side Z=0) -> world for the rib at angle theta."""
    # rib frame -> world at theta=0: x = X, y = Z - WEB_MID, z = Y
    M = np.array([[1, 0, 0, 0],
                  [0, 0, 1, -WEB_MID],
                  [0, 1, 0, 0]], dtype=float)
    return m.transform(M.tolist()).rotate((0, 0, theta_deg))


def bracket_to_world(m, theta_deg, face=WEB_MID):
    # bracket Z = 0 is against the rib flat side (world y = -face), growing toward -y
    M = np.array([[1, 0, 0, 0],
                  [0, 0, -1, -face],
                  [0, 1, 0, 0]], dtype=float)
    return m.transform(M.tolist()).rotate((0, 0, theta_deg))


def lay_flat_2d(m):
    """For extruded rib-frame parts: rotate about Z so the part's XY footprint is minimal, drop to bed."""
    best = None
    for ang in np.arange(0, 180, 1.0):
        e = bbox(m.rotate((0, 0, ang)))
        score = max(e[0], e[1])
        if best is None or score < best[0]:
            best = (score, ang)
    r = m.rotate((0, 0, best[1]))
    b = r.bounding_box()
    return r.translate((-b[0], -b[1], -b[2]))


def drop(m):
    b = m.bounding_box()
    return m.translate((-b[0], -b[1], -b[2]))


# ----------------------------------------------------------------------------- surface error estimate
def surface_error():
    """Rough surface-accuracy estimate. Each mesh panel (bounded by two ribs and two hoops, all of
    which lie exactly on the paraboloid) is modelled as a tensioned membrane: its deviation w from
    the paraboloid obeys Laplacian(w) = Laplacian(z) = 1/F with w = 0 on the panel edges. A real
    hardware-cloth panel is stiffer than a membrane, so this is a pessimistic bound for a mesh that
    is pre-formed and tied every 50 mm. Solved by finite differences on a polar grid per panel."""
    lam = 299792458 / 1420.405751e6 * 1000
    radii = sorted(set([R_FLANGE_START] + HOOP_R + [D / 2]))
    dth = 2 * math.pi / N_RIBS
    ws, wts, pmax = [], [], []
    for r0, r1 in zip(radii[:-1], radii[1:]):
        nr, nt = 41, 41
        rs = np.linspace(r0, r1, nr)
        ts = np.linspace(0, dth, nt)
        hr, ht = rs[1] - rs[0], ts[1] - ts[0]
        w = np.zeros((nr, nt))
        for _ in range(6000):  # Gauss-Seidel / Jacobi on interior
            R = rs[1:-1, None]
            wn = ((w[2:, 1:-1] + w[:-2, 1:-1]) / hr ** 2
                  + (w[2:, 1:-1] - w[:-2, 1:-1]) / (2 * hr * R)
                  + (w[1:-1, 2:] + w[1:-1, :-2]) / (R ** 2 * ht ** 2)
                  - 1.0 / F) / (2 / hr ** 2 + 2 / (R ** 2 * ht ** 2))
            w[1:-1, 1:-1] = wn
        slope = rs[:, None] / (2 * F)
        dn = -w / np.sqrt(1 + slope ** 2)   # normal error; membrane sits on the focus side
        ws.append(dn.ravel())
        wts.append(np.repeat(rs, nt))
        pmax.append((r0, r1, float(np.max(np.abs(dn)))))
    e = np.concatenate(ws)
    wt = np.concatenate(wts)
    mean = np.average(e, weights=wt)
    rms = math.sqrt(np.average((e - mean) ** 2, weights=wt))
    return {"model": "tensioned membrane between ribs and hoops (pessimistic)",
            "max_normal_error_mm": float(np.max(np.abs(e))),
            "rms_normal_error_mm": rms,
            "ruze_efficiency": math.exp(-(4 * math.pi * rms / lam) ** 2),
            "per_ring_max_mm": [[round(a), round(b), round(c, 1)] for a, b, c in pmax],
            "wavelength_mm": lam}


# ----------------------------------------------------------------------------- main
def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "stl"
    os.makedirs(out, exist_ok=True)
    edges = plan_joints()
    report = {"focal_length_mm": F, "f_over_D": F_OVER_D, "depth_mm": z_surf(D / 2),
              "n_ribs": N_RIBS, "rib_joint_radii_mm": [round(e, 1) for e in edges], "parts": []}

    assembly = []
    parts = []
    ribs = rib_parts(edges)
    for name, m in ribs:
        parts.append((name, lay_flat_2d(m), N_RIBS, "flat side down, no supports"))
        for k in range(N_RIBS):
            assembly.append(rib_to_world(m, 360 * k / N_RIBS))
    for name, m in splice_plates(edges):
        parts.append((name, lay_flat_2d(m), N_RIBS, "flat, no supports"))
        # place in assembly
        for k in range(N_RIBS):
            if name.startswith("splice_outer"):
                mm = m.mirror((0, 0, 1))          # sits at Z in [-4, 0]
            else:
                mm = m.translate((0, 0, WEB_T))    # sits between flanges
            assembly.append(rib_to_world(mm, 360 * k / N_RIBS))

    hb = hub()
    parts.append(("hub", drop(hb), 1, "base down, no supports"))
    assembly.append(hb)

    br = bracket()
    parts.append(("rim_strut_bracket", drop(br), 4, "plate down, no supports (bore may want tree supports)"))
    strut_ribs = [k * N_RIBS // 4 for k in range(4)]
    for k in strut_ribs:
        assembly.append(bracket_to_world(br, 360 * k / N_RIBS))

    co = collar()
    parts.append(("feed_collar", drop(co), 1, "upright, no supports"))
    assembly.append(co)
    cs_ = collar_socket()
    parts.append(("collar_strut_socket", drop(cs_), 4, "tab down, no supports (bore may want tree supports)"))
    for k in range(4):
        assembly.append(bracket_to_world(cs_, 90 * k, LUG_T / 2))

    # struts (for preview only) and hoops
    a, b, u, L = strut_geometry()
    for k in strut_ribs:
        th = 360 * k / N_RIBS
        A = np.array([a[0], STRUT_W, a[1]]); U = np.array([u[0], 0, u[1]])
        tube = cyl_between(A + U * 5, A + U * (L - 5), EMT_OD / 2, 32)
        assembly.append(tube.rotate((0, 0, th)))
    for h in HOOP_R:
        c = pt(h, PEX_OD / 2)
        torus = Manifold.revolve(CrossSection.circle(PEX_OD / 2, 24).translate((float(c[0]), float(c[1]))), 180)
        assembly.append(torus)

    for name, m, qty, note in parts:
        e = bbox(m)
        fits = bool(max(e[0], e[1]) <= BED and e[2] <= 250)
        fn = os.path.join(out, f"{name}.stl")
        to_trimesh(m).export(fn)
        report["parts"].append({"file": f"{name}.stl", "qty": qty, "size_mm": [round(x, 1) for x in e],
                                "volume_cm3": round(m.volume() / 1000, 1), "fits_bed": fits,
                                "print": note})
    tm = trimesh.util.concatenate([to_trimesh(m) for m in assembly])
    tm.export(os.path.join(out, "..", "assembly_preview.stl"))
    a_, b_, u_, L_ = strut_geometry()
    report["strut"] = {"material": "1/2 in EMT conduit (17.9 mm OD)",
                       "socket_to_socket_mm": round(L_, 1),
                       "cut_length_mm": round(L_ - 10 - 2, 0),
                       "angle_above_horizontal_deg": round(math.degrees(math.atan2(u_[1], -u_[0])), 1)}
    report["hoops"] = [{"radius_mm": h, "pex_length_mm": round(2 * math.pi * (h - 0) , 0)} for h in HOOP_R]
    report["surface_error_estimate"] = surface_error()
    with open(os.path.join(out, "..", "parts_report.json"), "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
