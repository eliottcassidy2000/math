"""Draw the two three-contact types using concentric pentagons and radial contacts."""
from math import cos, pi, sin
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

scale = 2
im = Image.new("RGB", (1080 * scale, 430 * scale), "#fbfaf6")
draw = ImageDraw.Draw(im)
ink, blue, gold = "#182b35", "#36596a", "#b65a2e"


def font(size):
    return ImageFont.load_default(size=size * scale)


def label(x, y, value, size, color=ink):
    draw.text((x * scale, y * scale), value, font=font(size), fill=color, anchor="mm")


def point(cx, radius, angle):
    angle *= pi / 180
    return ((cx + radius * cos(angle)) * scale, (212 + radius * sin(angle)) * scale)


def panel(cx, heading, gaps, detail):
    label(cx, 33, heading, 26)
    for radius in (117, 67):
        draw.ellipse(((cx-radius)*scale,  (212-radius)*scale,
                      (cx+radius)*scale, (212+radius)*scale), outline=blue, width=3*scale)
    for i in range(3):
        angle = -90 + 120 * i
        draw.line([point(cx, 67, angle), point(cx, 117, angle)], fill=gold, width=4*scale)
    for radius, distances in zip((117, 67), gaps):
        for i, extra in enumerate(distances):
            angle = -90 + 120 * i
            for j in range(extra + 1):
                x, y = point(cx, radius, angle + 120 * j / (extra + 1))
                r = (6 if j else 7) * scale
                draw.ellipse([x-r, y-r, x+r, y+r], fill="#fbfaf6" if j else gold,
                             outline=blue if j else gold, width=2*scale)
    label(cx, 366, detail, 18, blue)


panel(270, "Odd union", ((0, 1, 1), (1, 0, 1)), "One adjacent contact pair on each ring")
panel(810, "Even union", ((0, 0, 2), (1, 1, 0)), "Two adjacent pairs outside, one inside")
label(540, 410, "Both graphs have ten vertices, two pentagons and three connecting edges.", 17)
im.resize((1080, 430), Image.Resampling.LANCZOS).save(Path(__file__).with_name("three-contacts.png"))
