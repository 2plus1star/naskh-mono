#!/usr/bin/env python3
"""Turn a proportional Arabic font into a monospaced one — by refitting each
glyph, not by squashing the whole font.

The problem: a proportional Arabic font has letters from ~250 units (alef) to
~1450 (isolated ṣād). No single scale factor fits that range into one cell.
So every glyph is fitted individually, with the cheapest tool for its case:

  narrow + joining   → kashida. The letter keeps its drawing; the connecting
                       stroke is lengthened to the cell edges, using the
                       font's own tatweel as the stroke profile.
  narrow, free       → centred in the cell (alef, dāl, rāʾ, Latin i/l).
  slightly too wide  → overhang. Ink may run past a *free* edge — the left
                       side of a final/isolated form, where the tail sweeps
                       into the word space — the way Kawkab's sīn does.
  too wide           → stem-preserving condensing. The glyph is rasterised and
                       each vertical slice is classified: slices crossing a
                       vertical stroke (stems, bowl sides, teeth) keep scale
                       1.0; slices that only cross horizontal strokes (the
                       baseline of sīn, the body of ṣād, kashida runs) absorb
                       the compression. Horizontal strokes don't get thinner
                       when you scale x — their thickness is vertical — so
                       squeezing *them* is nearly invisible, while squeezing
                       stems is what makes naive condensing look wrong.
                       Dots and other small detached shapes are moved, never
                       squeezed, and dot clusters move as a unit.

Joins are found geometrically — ink crossing the cell edge inside the tatweel's
y-band — so contextual alternates and ligatures are handled without knowing
the font's feature code. Mark anchors (GPOS mark/mkmk) are pushed through the
same x-mapping as their base glyph so harakat land where they did. Kerning is
dropped; it has no meaning on a fixed grid.

    .venv/bin/python monofy.py readex   [--cell 640] [--wide]
"""
import argparse, copy, json, math, os, re, sys
from collections import Counter, defaultdict

import numpy as np
import uharfbuzz as hb
from fontTools.ttLib import TTFont
from fontTools.ttLib.removeOverlaps import removeOverlaps
from fontTools.pens.basePen import BasePen
from fontTools.pens.recordingPen import RecordingPen, DecomposingRecordingPen
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.pens.boundsPen import BoundsPen
from fontTools.varLib import instancer

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "build", "src-fonts")

FONTS = {
    "readex": dict(path="readex-pro/ReadexPro[HEXP,wght].ttf",
                   loc={"wght": 400, "HEXP": 0}, family="Readex Mono", cell=660),
    "naskh":  dict(path="noto-naskh-arabic/NotoNaskhArabic[wght].ttf",
                   loc={"wght": 400}, family="Naskh Mono", cell=600),
    "maqroo": dict(path="maqroo/maqroo-regular.ttf",
                   loc=None, family="Maqroo Mono", cell=500),
}
# Cells were picked by eye from proof sheets (proofs/*-cells.png), not by
# choose_cell(): its cost model lands on the smallest cell it is offered,
# which squeezes the wide letters far harder than looks acceptable.
# Run with --auto to see what it picks anyway.

RES = 5                 # rasteriser resolution, font units per pixel
TONGUE = 34             # join overlap past the LEFT (exit) cell edge, see tongue()
JOIN_OVERLAP = 30       # kashida overlaps the letter by this much
OVERHANG_FREE_LEFT = 0.22   # of a cell: left edge free (final/isolated tails)
OVERHANG_FREE_RIGHT = 0.06  # of a cell: right edge free (initial/isolated)
LATIN_MARGIN = 0.05      # of a cell: minimum side bearing for non-Arabic glyphs
K_MIN = 0.30            # unprotected slices never scale below this
DROP_GSUB = {"liga", "dlig"}    # width-changing Latin ligatures
DROP_GPOS = {"kern", "dist"}


# ───────────────────────────── geometry ──────────────────────────────

class FlattenPen(BasePen):
    """Outline → list of closed polygons (TrueType quadratics subdivided)."""
    def __init__(self, glyphSet=None, steps=8):
        super().__init__(glyphSet)
        self.polys, self.cur, self.steps = [], None, steps

    def _moveTo(self, p):
        self.cur = [p]

    def _lineTo(self, p):
        self.cur.append(p)

    def _qCurveToOne(self, p1, p2):
        p0 = self.cur[-1]
        for i in range(1, self.steps + 1):
            t = i / self.steps
            a, b, c = (1 - t) ** 2, 2 * (1 - t) * t, t * t
            self.cur.append((a * p0[0] + b * p1[0] + c * p2[0],
                             a * p0[1] + b * p1[1] + c * p2[1]))

    def _curveToOne(self, p1, p2, p3):
        p0 = self.cur[-1]
        for i in range(1, self.steps + 1):
            t = i / self.steps
            a, b, c, d = (1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t ** 3
            self.cur.append((a * p0[0] + b * p1[0] + c * p2[0] + d * p3[0],
                             a * p0[1] + b * p1[1] + c * p2[1] + d * p3[1]))

    def _closePath(self):
        if self.cur and len(self.cur) > 2:
            self.polys.append(np.array(self.cur, float))
        self.cur = None

    _endPath = _closePath


def edges_of(polys):
    e = []
    for P in polys:
        Q = np.roll(P, -1, axis=0)
        e.append(np.hstack([P, Q]))
    return np.vstack(e) if e else np.zeros((0, 4))


def inside(E, x, y):
    """Nonzero-winding point-in-outline test."""
    x0, y0, x1, y1 = E.T
    up = (y0 <= y) & (y1 > y)
    dn = (y1 <= y) & (y0 > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = x0 + (y - y0) * (x1 - x0) / (y1 - y0)
    w = np.sum(up & (xi > x)) - np.sum(dn & (xi > x))
    return w != 0


def rasterize(E, x0, x1, y0, y1, res=RES):
    """Nonzero scanline fill → bool image, rows top-down; columns from x0."""
    xs = np.arange(x0, x1, res) + res / 2
    ys = np.arange(y1, y0, -res) - res / 2
    img = np.zeros((len(ys), len(xs)), bool)
    ex0, ey0, ex1, ey1 = E.T
    for r, y in enumerate(ys):
        up = (ey0 <= y) & (ey1 > y)
        dn = (ey1 <= y) & (ey0 > y)
        m = up | dn
        if not m.any():
            continue
        xi = ex0[m] + (y - ey0[m]) * (ex1[m] - ex0[m]) / (ey1[m] - ey0[m])
        d = np.where(up[m], 1, -1)
        o = np.argsort(xi)
        xi, d = xi[o], d[o]
        wind = np.cumsum(d)
        for i in range(len(xi) - 1):
            if wind[i] != 0:
                a = np.searchsorted(xs, xi[i])
                b = np.searchsorted(xs, xi[i + 1])
                img[r, a:b] = True
    return img, xs


def run_lengths(img, axis):
    """Length of the run of True each pixel sits in, along axis."""
    a = img if axis == 1 else img.T
    out = np.zeros(a.shape, np.int32)
    for i, row in enumerate(a):
        if not row.any():
            continue
        d = np.diff(np.concatenate([[0], row.astype(np.int8), [0]]))
        starts, ends = np.where(d == 1)[0], np.where(d == -1)[0]
        for s, e in zip(starts, ends):
            out[i, s:e] = e - s
    return out if axis == 1 else out.T


def protection_profile(img):
    """Per column, 0..1: how much this slice crosses a vertical stroke."""
    hr = run_lengths(img, 1).astype(float)
    vr = run_lengths(img, 0).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(img, vr / np.maximum(hr, 1), 0)
    # 1.0 once a run is ~1.8x taller than wide (a stem); 0 when square or flat.
    v = np.clip((ratio - 1.0) / 0.8, 0, 1)
    # ignore very short vertical runs (stroke ends, serifs, dot edges)
    v[vr < 0.6 * np.median(vr[img]) if img.any() else 0] = 0
    return v.max(axis=0) if img.any() else np.zeros(img.shape[1])


def gaussian(a, sigma_px):
    if sigma_px <= 0:
        return a
    r = int(3 * sigma_px) + 1
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma_px) ** 2)
    k /= k.sum()
    return np.convolve(np.pad(a, r, mode="edge"), k, mode="valid")


# ────────────────────────── contours & mapping ──────────────────────────

def record_contours(glyphset, name):
    """Decomposed outline as a list of contours (each a RecordingPen value)."""
    rp = DecomposingRecordingPen(glyphset)
    glyphset[name].draw(rp)
    contours, cur = [], []
    for op, args in rp.value:
        cur.append((op, args))
        if op in ("closePath", "endPath"):
            contours.append(cur); cur = []
    if cur:
        contours.append(cur)
    return contours


def contour_points(c):
    return [p for op, args in c for p in args if op not in ("closePath", "endPath") and p is not None]


def bbox(pts):
    a = np.array(pts, float)
    return a[:, 0].min(), a[:, 1].min(), a[:, 0].max(), a[:, 1].max()


def signed_area(c):
    fp = FlattenPen()
    for op, args in c:
        getattr(fp, op)(*args)
    if not fp.polys:
        return 0.0
    P = fp.polys[0]
    return 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])


def rigid_groups(contours, upm, outer_sign):
    """Indices of small detached contours (dots, small hamzas) grouped into
    clusters that should move as one rigid unit."""
    small = []
    boxes = [bbox(contour_points(c)) for c in contours]
    for i, (c, b) in enumerate(zip(contours, boxes)):
        w, h = b[2] - b[0], b[3] - b[1]
        if max(w, h) > 0.2 * upm:
            continue
        if np.sign(signed_area(c)) != outer_sign:
            continue              # a hole
        # contained in another contour's box → a counter/inner part, not a dot
        if any(j != i and boxes[j][0] <= b[0] and boxes[j][2] >= b[2]
               and boxes[j][1] <= b[1] and boxes[j][3] >= b[3] for j in range(len(boxes))):
            continue
        small.append(i)
    # cluster dots closer than ~their own size
    groups, seen = [], set()
    for i in small:
        if i in seen:
            continue
        grp, stack = [], [i]
        seen.add(i)
        while stack:
            k = stack.pop(); grp.append(k)
            bk = boxes[k]; s = max(bk[2] - bk[0], bk[3] - bk[1])
            for j in small:
                if j in seen:
                    continue
                bj = boxes[j]
                gapx = max(bj[0] - bk[2], bk[0] - bj[2], 0)
                gapy = max(bj[1] - bk[3], bk[1] - bj[3], 0)
                if gapx < 0.9 * s and gapy < 0.9 * s:
                    seen.add(j); stack.append(j)
        groups.append(grp)
    return groups, boxes


class XMap:
    """Monotone x' = f(x), piecewise linear on a fine grid, linear outside."""
    def __init__(self, xs, fx, slope_lo=1.0, slope_hi=1.0):
        self.xs, self.fx, self.lo, self.hi = xs, fx, slope_lo, slope_hi

    @classmethod
    def shift(cls, dx):
        return cls(np.array([0.0, 1.0]), np.array([dx, dx + 1.0]))

    def __call__(self, x):
        xs, fx = self.xs, self.fx
        if x < xs[0]:
            return fx[0] + (x - xs[0]) * self.lo
        if x > xs[-1]:
            return fx[-1] + (x - xs[-1]) * self.hi
        return float(np.interp(x, xs, fx))


def replay(contour, pen, mapx):
    for op, args in contour:
        if op in ("closePath", "endPath"):
            getattr(pen, op)()
        else:
            getattr(pen, op)(*[None if p is None else (round(mapx(p[0])), round(p[1])) for p in args])


def tongue(pen, x, y0, y1):
    """Overlap for a left-hand (exit) join, drawn past the cell edge at x.

    Two joins that merely abut at the cell edge leave a hairline seam
    whenever both edges round inward or antialias to partial coverage.
    Microsoft's cursive-script guidance asks for >= 70/2048 em of overlap,
    all on the trailing side (the left, in RTL), never split across both;
    Glyphs' Arabic tutorial asks for it to come from the middle of the
    stroke butt, not a full-height block that would show as a dark notch.
    So: full band height at the edge, tapering to 40% at the tip. The next
    glyph's right-hand join stroke covers it completely."""
    h = y1 - y0
    pen.moveTo((round(x + 4), round(y0)))
    pen.lineTo((round(x - TONGUE), round(y0 + 0.3 * h)))
    pen.lineTo((round(x - TONGUE), round(y1 - 0.3 * h)))
    pen.lineTo((round(x + 4), round(y1)))
    pen.closePath()


def rect(pen, x0, y0, x1, y1):
    pen.moveTo((round(x0), round(y0)))
    pen.lineTo((round(x0), round(y1)))
    pen.lineTo((round(x1), round(y1)))
    pen.lineTo((round(x1), round(y0)))
    pen.closePath()


# ─────────────────────────────── fitting ───────────────────────────────

def condense_map(E, L, R, T, band, y_lo, y_hi, rigid_boxes):
    """Build f mapping [L, R] → [0, T] with stem-preserving compression."""
    img, xs = rasterize(E, L, R, y_lo, y_hi)
    # dots must not steer the profile
    for b in rigid_boxes:
        c0 = np.searchsorted(xs, b[0]); c1 = np.searchsorted(xs, b[2])
        r0 = int((y_hi - b[3]) / RES); r1 = int((y_hi - b[1]) / RES) + 1
        img[max(r0, 0):r1, c0:c1] = False
    p = protection_profile(img)
    p = np.clip(gaussian(p, 2.0), 0, 1)
    W = R - L
    U = np.sum(1 - p) * RES
    k = 1 - (W - T) / U if U > 1e-6 else 0
    if k < K_MIN:
        k = K_MIN
    s = 1 - (1 - k) * (1 - p)
    s = gaussian(s, 3.0)
    s *= T / (np.sum(s) * RES)          # exact fit; may also scale stems
    edges = np.concatenate([[L], xs + RES / 2])
    f = np.concatenate([[0.0], np.cumsum(s * RES)])
    edges[-1] = R; f[-1] = T
    stem_scale = float(np.max(s))       # < 1 means stems had to give too
    return XMap(edges, f, s[0], s[-1]), stem_scale, k


def fit_glyph(ctx, name, contours=None, adv=None):
    """Return (drawer, xmap, cells, report) for one base glyph.

    contours/adv may be passed in to fit a composite unit (see lam-alef
    pairs in build()) instead of the named glyph's own outline."""
    gs, C, upm = ctx["gs"], ctx["cell"], ctx["upm"]
    if adv is None:
        adv = ctx["hmtx"][name][0]
    if contours is None:
        contours = record_contours(gs, name)
    if not contours:
        return None
    fp = FlattenPen()
    for c in contours:
        for op, args in c:
            getattr(fp, op)(*args)
    E = edges_of(fp.polys)
    pts = np.vstack(fp.polys)
    ix0, iy0, ix1, iy1 = pts[:, 0].min(), pts[:, 1].min(), pts[:, 0].max(), pts[:, 1].max()

    ty0, ty1 = ctx["band"]
    ys = np.linspace(ty0 + 0.2 * (ty1 - ty0), ty1 - 0.2 * (ty1 - ty0), 3)
    def joins_at(x):
        return sum(inside(E, x, y) for y in ys) >= 2
    # Ink must reach the edge itself. Fonts differ on whether a join stroke
    # overshoots the edge (Naskh) or stops exactly on it (Readex), so test
    # just inside, never beyond — testing beyond silently missed every
    # Readex right-hand join and left medial letters floating mid-cell.
    jl = adv > 0 and joins_at(12) and joins_at(1)
    jr = adv > 0 and joins_at(adv - 12) and joins_at(adv - 1)
    if ctx["is_arabic"](name) is False:
        jl = jr = False

    groups, boxes = rigid_groups(contours, upm, ctx["outer_sign"])
    rigid_idx = {i for g in groups for i in g}
    rigid_boxes = [boxes[i] for i in rigid_idx]

    L = 0.0 if jl else ix0
    R = float(adv) if jr else ix1
    W = R - L
    cells = ctx["cells_for"](name, W)
    Ct = C * cells
    over_l = 0 if jl else OVERHANG_FREE_LEFT * C
    over_r = 0 if jr else OVERHANG_FREE_RIGHT * C
    if not jl and not jr:                  # free both sides: split overhang
        over_l = over_r = min(over_l, over_r) + 0.5 * abs(OVERHANG_FREE_LEFT - OVERHANG_FREE_RIGHT) * C
    T_max = Ct + over_l + over_r
    if ctx["is_arabic"](name) is not True:
        # Latin, digits, punctuation: no tails to hang, and they need their
        # own side bearings or m/w/M/W touch their neighbours.
        margin = LATIN_MARGIN * C
        over_l = over_r = -margin
        T_max = Ct - 2 * margin

    rep = dict(adv=adv, W=round(W), jl=jl, jr=jr, cells=cells)
    kash_l = kash_r = None
    fit_w = min(Ct, T_max)
    if W <= fit_w:
        # Fits: centre the body, then run kashida from it to each joining edge.
        dx = (Ct - W) / 2 - L
        xmap = XMap.shift(dx)
        if jl and L + dx > 0:
            kash_l = (0, L + dx + JOIN_OVERLAP)
        if jr and R + dx < Ct:
            kash_r = (R + dx - JOIN_OVERLAP, Ct)
        rep["mode"] = "kashida" if (kash_l or kash_r) else "centre"
    elif W <= T_max:
        # Slightly wide: hang over a free edge instead of distorting.
        if jl and not jr:
            dx = -L                         # flush left join, overhang right
        elif jr and not jl:
            dx = Ct - R                     # flush right join, overhang left
        else:
            # free both sides: bias the spill toward the left (tail side)
            spill = W - Ct
            dx = -L - spill * over_l / (over_l + over_r)
        xmap = XMap.shift(dx)
        rep["mode"] = "overhang"
    else:
        T = T_max if not (jl and jr) else Ct
        if jl and jr:
            T = Ct
        f, stem_scale, k = condense_map(E, L, R, T, ctx["band"], iy0 - RES, iy1 + RES, rigid_boxes)
        # where does [0, T] sit in the cell?
        if jl and jr:
            off = 0.0
        elif jl:
            off = 0.0
        elif jr:
            off = Ct - T
        else:
            off = -over_l
        xmap = XMap(f.xs, f.fx + off, f.lo, f.hi)
        rep.update(mode="condense", ratio=round(T / W, 2), k=round(k, 2), stems=round(stem_scale, 2))

    # rigid groups: move, don't squeeze
    rigid_map = {}
    for g in groups:
        gx0 = min(boxes[i][0] for i in g); gx1 = max(boxes[i][2] for i in g)
        cx = (gx0 + gx1) / 2
        d = xmap(cx) - cx
        for i in g:
            rigid_map[i] = XMap.shift(d)

    def draw(pen, idx=None, dx=0, kash=True):
        """Draw the refitted outline. idx limits it to some contours and dx
        shifts the result — both only used to split a fitted pair back up."""
        for i, c in enumerate(contours):
            if idx is None or i in idx:
                m = rigid_map.get(i, xmap)
                replay(c, pen, lambda x, m=m: m(x) + dx)
        if kash and kash_l:
            rect(pen, kash_l[0] + dx, ty0, kash_l[1] + dx, ty1)
        if kash and kash_r:
            rect(pen, kash_r[0] + dx, ty0, kash_r[1] + dx, ty1)
        if kash and jl:
            tongue(pen, dx, ty0, ty1)

    return draw, xmap, cells, rep


# ─────────────────────────────── font I/O ───────────────────────────────

def corpus_text():
    root = os.path.join(HERE, "..")
    parts = [open(os.path.join(root, "dialects.tsv"), encoding="utf-8").read()]
    def walk(o):
        if isinstance(o, str):
            parts.append(o)
        elif isinstance(o, dict):
            for v in o.values(): walk(v)
        elif isinstance(o, list):
            for v in o: walk(v)
    walk(json.load(open(os.path.join(root, "etym.json"), encoding="utf-8")))
    return "\n".join(parts)


def glyph_frequencies(path, text):
    face = hb.Face(hb.Blob.from_file_path(path))
    font = hb.Font(face)
    names = TTFont(path).getGlyphOrder()
    cnt = Counter()
    for line in text.splitlines():
        for chunk in re.findall(r"[؀-ۿݐ-ݿﭐ-﷿ﹰ-﻿ً-ٟ ]+", line):
            b = hb.Buffer(); b.add_str(chunk); b.guess_segment_properties()
            hb.shape(font, b)
            for gi in b.glyph_infos:
                cnt[names[gi.codepoint]] += 1
    return cnt


def choose_cell(widths, freq, joins, lo=380, hi=900):
    """Cell minimising a frequency-weighted distortion cost.

    Compression costs 3x per log-unit what padding does: kashida and white
    space read as 'mono'; squeezed letters read as broken."""
    best = None
    for C in range(lo, hi + 1, 10):
        cost = 0.0
        for g, n in freq.items():
            if g not in widths:
                continue
            w = widths[g]
            jl, jr = joins.get(g, (False, False))
            allow = C + (0 if jl else OVERHANG_FREE_LEFT * C) + (0 if jr else OVERHANG_FREE_RIGHT * C)
            if w > allow:
                cost += n * 3.0 * math.log(w / allow) ** 2
            elif w < C:
                cost += n * (0.6 if (jl or jr) else 0.35) * math.log(C / max(w, 1)) ** 2
        if best is None or cost < best[1]:
            best = (C, cost)
    return best[0]


def drop_features(table, tags):
    if not table.table.FeatureList:
        return
    keep = [i for i, fr in enumerate(table.table.FeatureList.FeatureRecord) if fr.FeatureTag not in tags]
    remap = {old: new for new, old in enumerate(keep)}
    table.table.FeatureList.FeatureRecord = [table.table.FeatureList.FeatureRecord[i] for i in keep]
    table.table.FeatureList.FeatureCount = len(keep)
    for sr in table.table.ScriptList.ScriptRecord:
        langs = [sr.Script.DefaultLangSys] + [l.LangSys for l in sr.Script.LangSysRecord]
        for ls in langs:
            if ls is None:
                continue
            ls.FeatureIndex = [remap[i] for i in ls.FeatureIndex if i in remap]
            ls.FeatureCount = len(ls.FeatureIndex)
            if ls.ReqFeatureIndex != 0xFFFF:
                ls.ReqFeatureIndex = remap.get(ls.ReqFeatureIndex, 0xFFFF)


def remap_anchors(font, xmaps):
    """Push base/ligature mark anchors through their glyph's x-mapping."""
    if "GPOS" not in font:
        return 0
    n = 0
    def fix(anchor, xm):
        nonlocal n
        a = copy.deepcopy(anchor)
        a.XCoordinate = round(xm(a.XCoordinate))
        if a.Format == 2:
            a.Format = 1
            del a.AnchorPoint
        n += 1
        return a
    for lk in font["GPOS"].table.LookupList.Lookup:
        for st in lk.SubTable:
            t = lk.LookupType
            if t == 9:
                st = st.ExtSubTable; t = st.LookupType
            if t == 4:
                for g, rec in zip(st.BaseCoverage.glyphs, st.BaseArray.BaseRecord):
                    if g in xmaps:
                        rec.BaseAnchor = [fix(a, xmaps[g]) if a else a for a in rec.BaseAnchor]
            elif t == 5:
                for g, att in zip(st.LigatureCoverage.glyphs, st.LigatureArray.LigatureAttach):
                    if g in xmaps:
                        for comp in att.ComponentRecord:
                            comp.LigatureAnchor = [fix(a, xmaps[g]) if a else a for a in comp.LigatureAnchor]
    return n


def is_arabic_factory(font):
    """name → True/False/None. Uses cmap and GSUB closure from Arabic codepoints."""
    cmap = font.getBestCmap()
    ar = {g for cp, g in cmap.items() if 0x0600 <= cp <= 0x08FF or 0xFB50 <= cp <= 0xFEFF}
    lat = {g for cp, g in cmap.items() if cp < 0x0600}
    # GSUB closure: anything reachable from Arabic glyphs is Arabic.
    if "GSUB" in font:
        changed = True
        while changed:
            changed = False
            for lk in font["GSUB"].table.LookupList.Lookup:
                for st in lk.SubTable:
                    if lk.LookupType == 7:
                        st = st.ExtSubTable
                    outs = []
                    if hasattr(st, "mapping"):
                        for a, b in st.mapping.items():
                            if a in ar:
                                outs += [b] if isinstance(b, str) else list(b)
                    if hasattr(st, "alternates"):
                        for a, b in st.alternates.items():
                            if a in ar:
                                outs += list(b)
                    if hasattr(st, "ligatures"):
                        for a, ligs in st.ligatures.items():
                            if a in ar:
                                outs += [l.LigGlyph for l in ligs]
                    for o in outs:
                        if o not in ar:
                            ar.add(o); changed = True
    def f(name):
        if name in ar:
            return True
        if name in lat:
            return False
        return None
    return f


def build(key, cell=None, wide=False, out_dir=None, auto=False):
    spec = FONTS[key]
    path = os.path.join(SRC, spec["path"])
    font = TTFont(path)
    if spec["loc"]:
        font = instancer.instantiateVariableFont(font, spec["loc"], inplace=False)
        tmp = os.path.join(HERE, "out", f".{key}-static.ttf")
        font.save(tmp)
        path = tmp
        font = TTFont(path)
    # Composites must go first: ض is ص + a dot component, and refitting ص
    # in place would silently drag every composite built on it along.
    decompose_all(font)
    # Overlap-free outlines: cleaner rasterising and clean kashida unions.
    removeOverlaps(font)

    upm = font["head"].unitsPerEm
    gs = font.getGlyphSet()
    hmtx = font["hmtx"].metrics
    cmap = font.getBestCmap()
    order = font.getGlyphOrder()
    gdef = font["GDEF"].table.GlyphClassDef.classDefs if "GDEF" in font and font["GDEF"].table.GlyphClassDef else {}

    tat = cmap.get(0x0640)
    b = BoundsPen(gs); gs[tat].draw(b)
    band = (b.bounds[1], b.bounds[3])

    # outer-contour orientation of this font (TrueType: clockwise → negative)
    oc = record_contours(gs, cmap[ord("o")] if ord("o") in cmap else cmap[0x0647])
    outer_sign = np.sign(min((signed_area(c) for c in oc), key=lambda a: -abs(a)))

    is_ar = is_arabic_factory(font)

    def cells_for(name, W, C_=None):
        C_ = C_ or ctx["cell"]
        if gdef.get(name) == 2:                  # ligature
            return max(1, min(3, round(W / (C_ * 1.25))))
        if wide and W > 1.7 * C_ and is_ar(name):
            return 2
        return 1

    ctx = dict(gs=gs, upm=upm, hmtx=hmtx, band=band, outer_sign=outer_sign,
               is_arabic=is_ar, cells_for=cells_for, cell=cell)

    # ---- choose the cell from real usage on the site
    if not cell and not auto:
        cell = spec["cell"]
    if not cell:
        freq = glyph_frequencies(path, corpus_text())
        widths, joins = {}, {}
        for g in freq:
            r = fit_probe(ctx, g)
            if r:
                widths[g], joins[g] = r
        cell = choose_cell(widths, freq, joins)
    ctx["cell"] = cell
    C = cell

    # ---- refit every glyph
    glyf = font["glyf"]
    xmaps, report = {}, {}

    # Lam-alef drawn as TWO glyphs that overlap into one shape (Noto Naskh
    # does this). Fitted separately they come apart into a lam and an alef
    # a cell apart, so each pair is fitted as one unit into one cell and then
    # split back: alef keeps the cell, lam gets advance 0 and draws leftwards
    # into it from the alef's left edge.
    pairs = lam_alef_pairs(path)
    done = set()
    for g_alef, g_lam, off in pairs:
        ca = record_contours(gs, g_alef)
        cl = [[(op, [None if p is None else (p[0] + off, p[1]) for p in args]) for op, args in c]
              for c in record_contours(gs, g_lam)]
        res = fit_glyph(ctx, g_alef, contours=ca + cl, adv=off + hmtx[g_lam][0])
        draw, xmap, cells, rep_ = res
        na = set(range(len(ca))); nl = set(range(len(ca), len(ca) + len(cl)))
        if g_alef not in done:
            pen = TTGlyphPen(None); draw(pen, idx=na); glyf[g_alef] = pen.glyph()
            hmtx[g_alef] = (C * cells, 0); xmaps[g_alef] = xmap
            report[g_alef] = dict(rep_, mode="pair:" + rep_["mode"], partner=g_lam)
        if g_lam not in done:
            pen = TTGlyphPen(None); draw(pen, idx=nl, dx=-C * cells, kash=False)
            glyf[g_lam] = pen.glyph()
            hmtx[g_lam] = (0, 0)
            xmaps[g_lam] = XMap(xmap.xs - off, xmap.fx - C * cells, xmap.lo, xmap.hi)
            report[g_lam] = dict(rep_, mode="pair:lam", partner=g_alef)
        done |= {g_alef, g_lam}

    for name in order:
        if name in done:
            continue
        adv = hmtx[name][0]
        cls = gdef.get(name)
        if cls == 3 or (adv == 0 and name not in (".notdef",)):
            continue                              # marks and zero-width stay
        res = fit_glyph(ctx, name)
        if res is None:                           # empty: spaces etc.
            hmtx[name] = (C, 0)
            continue
        draw, xmap, cells, rep = res
        pen = TTGlyphPen(None)
        draw(pen)
        glyf[name] = pen.glyph()
        xmaps[name] = xmap
        report[name] = rep
        hmtx[name] = (C * cells, 0)

    # tatweel: one full cell of stroke
    pen = TTGlyphPen(None)
    rect(pen, 0, band[0], C, band[1])
    tongue(pen, 0, band[0], band[1])
    glyf[tat] = pen.glyph()
    hmtx[tat] = (C, 0)

    removeOverlaps(font)
    for name in order:
        g = glyf[name]
        g.recalcBounds(glyf)
        hmtx[name] = (hmtx[name][0], getattr(g, "xMin", 0) if g.numberOfContours else 0)

    n_anchor = remap_anchors(font, xmaps)
    if "GSUB" in font:
        drop_features(font["GSUB"], DROP_GSUB)
        n_lig = drop_long_ligatures(font, is_ar)
        if n_lig:
            print(f"  dropped {n_lig} Arabic ligature(s) of 3+ letters (e.g. the Allah glyph)")
    if "GPOS" in font:
        drop_features(font["GPOS"], DROP_GPOS)
    if "kern" in font:
        del font["kern"]

    # ---- metadata
    fam = spec["family"] + (" Wide" if wide else "")
    ps = fam.replace(" ", "") + "-Regular"
    name = font["name"]
    for rec in list(name.names):
        if rec.nameID in (1, 3, 4, 6, 16, 17, 21, 22, 25):
            name.removeNames(nameID=rec.nameID)
    name.setName(fam, 1, 3, 1, 0x409); name.setName("Regular", 2, 3, 1, 0x409)
    name.setName(f"{ps};monofy", 3, 3, 1, 0x409); name.setName(f"{fam} Regular", 4, 3, 1, 0x409)
    name.setName(ps, 6, 3, 1, 0x409)
    font["post"].isFixedPitch = 1
    font["OS/2"].panose.bProportion = 9
    font["OS/2"].xAvgCharWidth = C
    font["hhea"].advanceWidthMax = max(a for a, _ in hmtx.values())
    for t in ("STAT", "HVAR", "MVAR", "DSIG", "hdmx", "LTSH", "VDMX"):
        if t in font:
            del font[t]

    out_dir = out_dir or os.path.join(HERE, "out")
    out = os.path.join(out_dir, f"{ps}.ttf")
    font.save(out)
    summary = Counter(r["mode"] for r in report.values())
    with open(os.path.join(out_dir, f"{key}{'-wide' if wide else ''}-report.json"), "w") as fh:
        json.dump(dict(cell=C, band=band, modes=summary, glyphs=report), fh, ensure_ascii=False, indent=1, default=str)
    print(f"{key}: cell {C} ({C / upm:.3f} em) → {os.path.relpath(out, HERE)}")
    print(f"  {dict(summary)}  anchors remapped: {n_anchor}")
    return out, C


def drop_long_ligatures(font, is_ar):
    """Remove Arabic ligatures of 3+ components. A word-ligature like ﷲ cannot
    sit honestly on a grid: crammed into one cell it is a blot, spread over
    four it floats. Mono text shows the letters. Lam-alef (2) stays."""
    n = 0
    for lk in font["GSUB"].table.LookupList.Lookup:
        for st in lk.SubTable:
            t = lk.LookupType
            if t == 7:
                st = st.ExtSubTable; t = st.LookupType
            if t != 4:
                continue
            for first in list(st.ligatures):
                if not is_ar(first):
                    continue
                keep = [l for l in st.ligatures[first] if len(l.Component) < 2]
                n += len(st.ligatures[first]) - len(keep)
                if keep:
                    st.ligatures[first] = keep
                else:
                    del st.ligatures[first]
    return n


def lam_alef_pairs(path):
    """(alef glyph, lam glyph, lam x-offset) for every lam+alef that shapes
    to two base glyphs instead of one ligature."""
    face = hb.Face(hb.Blob.from_file_path(path)); font = hb.Font(face)
    names = TTFont(path).getGlyphOrder()
    def shape(text):
        b = hb.Buffer(); b.add_str(text); b.guess_segment_properties()
        hb.shape(font, b)
        byc = defaultdict(list)
        for gi, pos in zip(b.glyph_infos, b.glyph_positions):
            if pos.x_advance:
                byc[gi.cluster].append((names[gi.codepoint], pos.x_advance))
        return byc
    out = []
    for alef in "\u0627\u0623\u0625\u0622\u0671":
        for pre in ("", "\u0628"):              # initial lam, medial lam
            li = len(pre)
            byc = shape(pre + "\u0644" + alef)
            if len(byc.get(li, [])) == 1 and len(byc.get(li + 1, [])) == 1:
                (g_lam, _), (g_alef, a_adv) = byc[li][0], byc[li + 1][0]
                # The lam it picks before beh is the ordinary joining lam. If
                # alef gets that same lam, this is a normal join, not a pair.
                normal = shape(pre + "\u0644\u0628").get(li, [(None,)])[0][0]
                if g_lam == normal:
                    continue
                if (g_alef, g_lam, a_adv) not in out:
                    out.append((g_alef, g_lam, a_adv))
    return out


def decompose_all(font):
    gs = font.getGlyphSet()
    glyf = font["glyf"]
    flat = {}
    for name in font.getGlyphOrder():
        if glyf[name].isComposite():
            rp = DecomposingRecordingPen(gs)
            gs[name].draw(rp)
            pen = TTGlyphPen(None)
            rp.replay(pen)
            flat[name] = pen.glyph()
    for name, g in flat.items():
        glyf[name] = g


def fit_probe(ctx, name):
    """(width W, (jl, jr)) without building anything — for choosing the cell."""
    gs = ctx["gs"]; adv = ctx["hmtx"][name][0]
    contours = record_contours(gs, name)
    if not contours or adv == 0:
        return None
    fp = FlattenPen()
    for c in contours:
        for op, args in c:
            getattr(fp, op)(*args)
    E = edges_of(fp.polys); pts = np.vstack(fp.polys)
    ty0, ty1 = ctx["band"]
    ys = np.linspace(ty0 + 0.2 * (ty1 - ty0), ty1 - 0.2 * (ty1 - ty0), 3)
    j = lambda x: sum(inside(E, x, y) for y in ys) >= 2
    jl = j(12) and j(1); jr = j(adv - 12) and j(adv - 1)
    L = 0 if jl else pts[:, 0].min(); R = adv if jr else pts[:, 0].max()
    return R - L, (jl, jr)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("fonts", nargs="*", default=list(FONTS))
    ap.add_argument("--cell", type=int)
    ap.add_argument("--wide", action="store_true", help="allow 2-cell glyphs for very wide letters")
    ap.add_argument("--out-dir")
    ap.add_argument("--auto", action="store_true", help="choose the cell from site text frequencies")
    a = ap.parse_args()
    if a.out_dir:
        os.makedirs(a.out_dir, exist_ok=True)
    for k in a.fonts:
        build(k, cell=a.cell, wide=a.wide, out_dir=a.out_dir, auto=a.auto)
