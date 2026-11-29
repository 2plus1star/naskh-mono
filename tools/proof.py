#!/usr/bin/env python3
"""Render proof sheets: original vs mono, with the cell grid drawn in.

    .venv/bin/python proof.py out.png FONT[:label] FONT[:label] ... --text "..."
"""
import argparse, subprocess, tempfile, os
from PIL import Image, ImageDraw, ImageFont
from fontTools.ttLib import TTFont

SAMPLES = [
    "سمش صضط شمس صبر ضيف بصل مسجد",
    "بيت نبيل تبتسم ثلاثة يتبين قلب",
    "حجر خبز عجين غيم فلفل قمر كتب",
    "لا للا الله هلال ملك ولد وردة",
    "الجزائرية المغربية الدارجة بزاف",
]


def render(font, text, size, margin, grid):
    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as t:
        out = t.name
    subprocess.run(["hb-view", f"--font-size={size}", f"--margin={margin}",
                    "--background=#ffffff", "--foreground=#000000",
                    "-o", out, font, text], check=True)
    im = Image.open(out).convert("RGB")
    os.unlink(out)
    if grid:
        f = TTFont(font)
        cell = f["OS/2"].xAvgCharWidth * size / f["head"].unitsPerEm
        d = ImageDraw.Draw(im)
        x = margin
        while x <= im.width - margin + 1:
            d.line([(x, 0), (x, im.height)], fill=(255, 120, 120), width=1)
            x += cell
    return im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("fonts", nargs="+")
    ap.add_argument("--size", type=int, default=56)
    ap.add_argument("--text", action="append")
    a = ap.parse_args()
    texts = a.text or SAMPLES
    rows = []
    lab = ImageFont.load_default()
    for spec in a.fonts:
        path, _, label = spec.partition(":")
        mono = "Mono" in os.path.basename(path)
        for t in texts:
            rows.append((label or os.path.basename(path), render(path, t, a.size, 16, mono)))
    W = max(im.width for _, im in rows) + 120
    H = sum(im.height for _, im in rows)
    sheet = Image.new("RGB", (W, H), "white")
    y = 0
    d = ImageDraw.Draw(sheet)
    for label, im in rows:
        sheet.paste(im, (W - im.width, y))
        d.text((4, y + im.height // 2), label, fill=(0, 0, 200), font=lab)
        y += im.height
    sheet.save(a.out)
    print(a.out, sheet.size)


if __name__ == "__main__":
    main()
