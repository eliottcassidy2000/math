"""Plot the two lattice sections and the one-carry comparison matrix (Pillow)."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

from gauss_carry_staircase import carries, layer

ink = "#153444"
teal, pale = "#157670", "#D7E8E7"
gold, beige = "#D9651C", "#F7E5CE"
bg, muted = "#FCFCF8", "#506772"
im = Image.new("RGB", (1512, 672), bg)
draw = ImageDraw.Draw(im)


def label(x, y, s, size=20, bold=False, color=ink):
    for name in (("Arial Bold.ttf", "DejaVuSans-Bold.ttf") if bold else
                 ("Arial.ttf", "DejaVuSans.ttf")):
        try:
            f = ImageFont.truetype(name, size=size)
            break
        except OSError:
            pass
    else:
        raise RuntimeError("Install Arial or DejaVu Sans")
    draw.text((x, y), s, font=f, fill=color)


label(40, 23, "Where Rule 90 stops and the next bit begins", 34, True)
label(40, 71, "Each square represents an integer point inside the open quarter disk. The cap includes the chord.", 21, color=muted)
for r, left in ((31, 40), (32, 548)):
    bottom = 550
    s = 12
    label(left, 120, f"Radius {r}", 24, True)
    live = ones = 0
    for x in range(r):
        for y in range(r):
            if x*x + y*y >= r*r:
                continue
            c = carries(x, y)
            if x+y < r:
                color = teal if c == 0 else pale
            else:
                color = teal if c == 0 else (gold if c == 1 else beige)
                live += c == 0
                ones += c == 1
            j, i = left+s*x, bottom-s*(y+1)
            draw.rectangle((j, i, j+s-2, i+s-2), fill=color)
    draw.line((left, bottom-s*r, left+s*r, bottom), fill=ink, width=2)
    label(left, 563, f"Cap     {live} carry-free   /   {ones} one-carry", 20, True)
left, top = 1056, 166
label(left, 120, "Radius 32, indexed by excess", 24, True)
for ell, row in enumerate(layer(32)):
    for u in range(16):
        x, y = left+24*u, top+24*ell
        draw.rectangle((x, y, x+21, y+21), fill=gold if row >> u & 1 else "#EEEDE7")
draw.rectangle((left-3, top-3, left+288, top+288), outline=ink, width=2)
label(left, 563, "The first 12 rows give 12 pivots.", 20, True)
for x, color, txt in ((40, teal, "No carries"), (310, pale, "Other staircase points"),
                      (730, gold, "One carry in cap"), (1100, beige, "More carries in cap")):
    draw.rectangle((x, 619, x+20, 639), fill=color)
    label(x+32, 617, txt, 20, color=muted)
im.save(Path(__file__).with_name("gauss-carry.png"))
