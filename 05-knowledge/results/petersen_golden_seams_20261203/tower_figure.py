"""Draw the checked C5 lift. Run with Python 3 and Pillow from any directory."""
from math import cos, pi, sin
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

from tower_check import lift, pentagons
from voltage import graph


HERE = Path(__file__).resolve().parent
WIDTH, HEIGHT, SCALE = 1800, 1080, 2
PAPER, INK, MUTED = "#FFFFFF", "#152D37", "#465C65"
GOLD, TEAL, GRAY = "#A6530B", "#006F78", "#8A989E"
image = Image.new("RGB", (WIDTH*SCALE, HEIGHT*SCALE), PAPER)
draw = ImageDraw.Draw(image)


def point(x, y):
    return round(x*SCALE), round(y*SCALE)


def text(x, y, words, size=22, bold=False, color=INK, anchor="lm"):
    names = (["DejaVuSans-Bold.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"]
             if bold else
             ["DejaVuSans.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf"])
    for name in names:
        try:
            font = ImageFont.truetype(name, round(size*SCALE))
            break
        except OSError:
            continue
    else:
        raise RuntimeError("Install DejaVu Sans or Arial to render this figure")
    draw.text(point(x,y), words, fill=color, font=font, anchor=anchor)


def line(points, color, width=3):
    draw.line([point(*p) for p in points], fill=color, width=round(width*SCALE), joint="curve")


def disc(x, y, radius, fill, outline=None, width=2):
    draw.ellipse([point(x-radius,y-radius),point(x+radius,y+radius)],
                 fill=fill, outline=outline, width=round(width*SCALE))


def bezier(p0, control, p1):
    for i in range(81):
        t = i/80
        yield tuple((1-t)**2*a+2*t*(1-t)*b+t*t*c for a,b,c in zip(p0,control,p1))


def actual_graph():
    base = graph(5, [(x, (x+1)%5) for x in range(5)])
    lifted, group = lift(base)
    assert group == 4 and all(len(row) == 4 for row in lifted)
    counts = pentagons(lifted)
    horizontal = [set(5*y+j for y in ((x-1)%5,(x+1)%5) for j in range(5)
                      if 5*y+j in lifted[5*x+i]) for x in range(5) for i in range(5)]
    parts, seen = [], set()
    for v in range(25):
        if v in seen:
            continue
        component, todo = set(), [v]
        while todo:
            w = todo.pop()
            if w not in component:
                component.add(w)
                todo.extend(horizontal[w]-component)
        seen.update(component)
        parts.append(component)
    assert sorted(map(len,parts)) == [5,20]
    assert all(counts[5*x:5*x+5] == [12,11,11,11,11] for x in range(5))
    return lifted


def draw_seed():
    corners = [(144+65*cos(-pi/2+2*pi*i/5), 208+65*sin(-pi/2+2*pi*i/5)) for i in range(5)]
    line(corners+[corners[0]], INK, 3)
    for i,(x,y) in enumerate(corners):
        disc(x,y,15,INK)
        text(x,y,str(i),17,True,PAPER,"mm")
    text(260,162,"Seed cycle",30,True)
    text(260,207,"Replace each seed vertex by a pentagon.",24)
    text(260,244,"Match the five addresses across each seed edge.",24)


def draw_strip(adj):
    xs = [160,453,746,1039,1332,1630]
    ys = [388,470,552,634,716]
    orders = [[(pow(2,x,5)*r)%5 for r in range(5)] for x in range(5)] + [list(range(5))]
    pos = [{i:(x,ys[r]) for r,i in enumerate(order)} for x,order in zip(xs,orders)]
    depicted = set()

    # Real matchings come from graph adjacency, including the inverse slope on the seam.
    for x in range(5):
        y = (x+1)%5
        for i in range(5):
            v = 5*x+i
            w, = (w for w in adj[v] if w//5 == y)
            j = w%5
            assert j == (i*(2 if x<4 else 3))%5
            color = GOLD if i==0 else TEAL
            line([pos[x][i], pos[x+1][j]], color, 5 if i==0 else 3.5)
            depicted.add(tuple(sorted((v,w))))

    # Within a column, use straight edges on adjacent rows and routed arcs on longer jumps.
    for x in range(5):
        for i in range(5):
            j=(i+1)%5
            p,q = pos[x][i],pos[x][j]
            span=abs(p[1]-q[1])//82
            side = -1 if i in (0,2,4) else 1
            control=(p[0]+side*(33+19*span), (p[1]+q[1])/2)
            vertices=[p,q] if span==1 else list(bezier(p,control,q))
            line(vertices, PAPER, 6)
            line(vertices, GRAY, 3)
            depicted.add(tuple(sorted((5*x+i,5*x+j))))
    assert depicted == {(v,w) for v,row in enumerate(adj) for w in row if v<w}

    for x in range(6):
        text(xs[x],326,"Fiber 0, repeated" if x==5 else f"Fiber {x}",
             23,True,MUTED if x==5 else INK,"mm")
        for i,(px,py) in pos[x].items():
            color = GOLD if i==0 else TEAL
            disc(px,py,19,PAPER)
            disc(px,py,16,PAPER if x==5 else color,color)
            text(px,py,str(i),18,True,color if x==5 else PAPER,"mm")


def main():
    adj = actual_graph()
    text(74,65,"The first Petersen lift of a pentagon",48,True)
    draw_seed()
    text(1060,161,"25 vertices   ·   50 edges   ·   degree 4",27,True)
    text(1060,207,"Gray edges form the five fiber pentagons.",23)
    text(1060,244,"Colored edges form two horizontal cycles.",23)
    line([(74,290),(1726,290)],"#D0DBDE",2)
    draw_strip(adj)
    text(900,766,"The right-hand column repeats fiber 0. Identify equal addresses at the two ends.",22,False,MUTED,"mm")
    line([(74,805),(1726,805)],"#D0DBDE",2)
    disc(89,859,11,GOLD)
    text(115,859,"One 5-cycle",29,True,GOLD)
    text(74,909,"Address 0 returns after one circuit.",23)
    text(74,947,"Each of its five vertices lies on 12 pentagons.",23)
    disc(900,859,11,TEAL)
    text(926,859,"One 20-cycle",29,True,TEAL)
    text(885,909,"Four circuits send address 1 through 3, 4, 2 and back to 1.",23)
    text(885,947,"Each of its twenty vertices lies on 11 pentagons.",23)
    text(74,1021,"At every vertex, 1 fiber pentagon + 10 pentagons using two fibers. Only address 0 adds a pentagon using all five fibers.",21,False,MUTED)
    image.resize((WIDTH,HEIGHT),Image.Resampling.LANCZOS).save(HERE/"tower_figure.png",dpi=(180,180))


if __name__ == "__main__":
    main()
