#!/usr/bin/env python3
"""Find broken joins: letter pairs that connect in the source font but come
apart in the mono build.

For every forward-joining letter X and every letter Y, the pair is shaped in
three contexts (XY, ـXY, XYـ), its ink is rasterised, and the number of
letter-sized ink blobs is counted (dots and marks are ignored by size). If the mono build has MORE blobs than the source for
the same text, a join that existed has a gap.

    .venv/bin/python gaps.py readex [naskh maqroo] [--wide]
"""
import sys, os
import numpy as np
import uharfbuzz as hb
from scipy import ndimage
from fontTools.ttLib import TTFont
import monofy

HERE = os.path.dirname(os.path.abspath(__file__))
# Letters that join to the following letter (dual-joining).
DUAL = "بتثجحخسشصضطظعغفقكلمنهيئىپچڤگکی"
ALL = DUAL + "اأإآدذرزوؤةژ"
CTX = ["{x}{y}", "ـ{x}{y}", "{x}{y}ـ", "ـ{x}{y}ـ"]


class Shaper:
    def __init__(self, path):
        self.tt = TTFont(path)
        self.gs = self.tt.getGlyphSet()
        self.hbf = hb.Font(hb.Face(hb.Blob.from_file_path(path)))
        self.names = self.tt.getGlyphOrder()
        self.cache = {}

    def polys(self, name):
        if name not in self.cache:
            fp = monofy.FlattenPen(self.gs)
            self.gs[name].draw(fp)
            self.cache[name] = fp.polys
        return self.cache[name]

    def blobs(self, text):
        b = hb.Buffer(); b.add_str(text); b.guess_segment_properties()
        hb.shape(self.hbf, b)
        polys, x = [], 0
        for gi, pos in zip(b.glyph_infos, b.glyph_positions):
            for P in self.polys(self.names[gi.codepoint]):
                polys.append(P + [x + pos.x_offset, pos.y_offset])
            x += pos.x_advance
        if not polys:
            return 0
        E = monofy.edges_of(polys)
        pts = np.vstack(polys)
        img, _ = monofy.rasterize(E, pts[:, 0].min() - 10, pts[:, 0].max() + 10,
                                  pts[:, 1].min() - 10, pts[:, 1].max() + 10, res=4)
        lab, n = ndimage.label(img, structure=np.ones((3, 3)))
        # Count letter bodies only. Dots that touch in the source and sit
        # apart on the grid are not a broken join (ـتتـ, گآ).
        sizes = np.bincount(lab.ravel())[1:]
        return int(np.sum(sizes > 1500))


def main():
    keys = [a for a in sys.argv[1:] if not a.startswith("--")] or list(monofy.FONTS)
    wide = "--wide" in sys.argv
    for key in keys:
        spec = monofy.FONTS[key]
        src = os.path.join(HERE, "out", f".{key}-static.ttf") if spec["loc"] else \
            os.path.join(monofy.SRC, spec["path"])
        fam = spec["family"].replace(" ", "") + ("Wide" if wide else "")
        mono = os.path.join(HERE, "out", f"{fam}-Regular.ttf")
        S, M = Shaper(src), Shaper(mono)
        bad = []
        for x in DUAL:
            for y in ALL:
                for c in CTX:
                    if c.endswith("\u0640") and y not in DUAL:
                        continue        # y cannot join a following tatweel
                    t = c.format(x=x, y=y)
                    if M.tt.getBestCmap().get(ord(x)) is None or M.tt.getBestCmap().get(ord(y)) is None:
                        continue
                    s, m = S.blobs(t), M.blobs(t)
                    if m > s:
                        bad.append((t, s, m))
        print(f"{fam}: {len(bad)} broken of {len(DUAL) * len(ALL) * len(CTX)} tested")
        # which glyph shows up most in the failures
        from collections import Counter
        cnt = Counter()
        for t, s, m in bad:
            b = hb.Buffer(); b.add_str(t); b.guess_segment_properties(); hb.shape(M.hbf, b)
            for gi in b.glyph_infos:
                cnt[M.names[gi.codepoint]] += 1
        print("  most implicated glyphs:", cnt.most_common(14))
        print("  examples:", " ".join(t.replace("ـ", "ـ") for t, _, _ in bad[:30]))


if __name__ == "__main__":
    main()
