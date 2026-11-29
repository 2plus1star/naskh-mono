# Naskh Mono

A monospaced Arabic font in two widths, made for
text-mode interfaces where every mark on the page sits on a character grid.

Based on [Noto Naskh Arabic 2.021 (Monotype Design Team, David Williams, Mohamad Dakak, Nizar Qandah)](https://github.com/notofonts/arabic).

![specimen](specimen.png)

| file | |
|---|---|
| `fonts/ttf/NaskhMono-Regular.ttf` | one cell for every letter |
| `fonts/ttf/NaskhMonoWide-Regular.ttf` | two cells for the widest letters (س ش ص ض, isolated/final) |

Cell: **600 units** (0.6 em) at 1000 UPM. At
font-size 23px the cell is about 14px.
Web fonts are in `fonts/webfonts/`.

## How it was made

This isn't a uniform squash. Each glyph is refitted on its own:

- **Narrow joining letters**: the letter keeps its drawing, and the font's own tatweel stroke is
  extended to the cell edges as kashida.
- **Narrow free letters** (ا د ر, Latin i/l): centred.
- **Slightly wide letters**: allowed to overhang a free edge (the tail side of final and isolated
  forms), the way Kawkab Mono's sīn does.
- **Very wide letters**: stem-preserving condensing. The glyph is rasterised, and vertical slices
  that cross a vertical stroke keep scale 1.0. Only the horizontal runs absorb the squeeze. Dots
  are moved, never squeezed.
- **Joins**: detected geometrically. Every exit join gets a tapered 34-unit overlap past the cell
  edge (on the trailing side only, following Microsoft's cursive-script guidance), so there are
  no hairline seams.
- **Marks**: mark anchors are pushed through the same mapping, so harakat stay put.
- **Dropped**: kerning, word-ligatures of 3+ letters (e.g. ﷲ) and Latin `liga`/`dlig`.

Checked: every advance is a whole number of cells, and so is every shaped line. 5,040 letter
pairs × 4 joining contexts show 0 broken joins against the source font (`tools/gaps.py`).
Instanced at wght 400 before conversion. Noto draws lam-alef as two overlapping glyphs; the pair is fitted as one unit in one cell.

The build scripts are in `tools/`. `monofy.py` expects the upstream font at the path in its
`FONTS` table.

## License

SIL Open Font License 1.1, see `OFL.txt`. The upstream copyright notices are preserved there and in the font's name table.
