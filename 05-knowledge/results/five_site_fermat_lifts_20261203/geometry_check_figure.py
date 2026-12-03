"""Draw the k=0 matching on the actual regular-five graph and a dodecahedral cube."""
from itertools import combinations, permutations, product
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from geometry_check import EDGES, FULL, carousel, parity


def main():
    scale = 2
    width, height = 1240, 660
    image = Image.new('RGB', (width*scale, height*scale), 'white')
    draw = ImageDraw.Draw(image)
    ink, slate, copper = '#152e3b', '#728890', '#a2441b'

    def line(a, b, color, weight):
        draw.line([tuple(round(v*scale) for v in p) for p in (a,b)],
                  fill=color, width=round(weight*scale))
    def dot(pt, r, fill):
        x,y=pt
        draw.ellipse([(x-r)*scale,(y-r)*scale,(x+r)*scale,(y+r)*scale], fill=fill)
    def label(pt, text, size, color=ink, bold=False, anchor='la'):
        face='Arial Bold.ttf' if bold else 'Arial.ttf'
        path=Path('/System/Library/Fonts/Supplemental')/face
        try:
            font=ImageFont.truetype(str(path),round(size*scale))
        except OSError:
            font=ImageFont.truetype('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf',
                                    round(size*scale))
        draw.text(tuple(v*scale for v in pt),text,font=font,fill=color,anchor=anchor)

    label((39,27),'A four-arc switch selects a cube',32,bold=True)
    label((40,78),'Regular tournaments on five sites',21,bold=True)
    label((664,78),'One of five cubes in the dodecahedron',21,bold=True)
    line((622,79),(622,615),'#cdd7d9',1)
    sheet=sorted({carousel(s) for s in permutations(range(5)) if not parity(s)})
    axes=sorted({min(t,FULL^t) for t in sheet})
    states=axes+[FULL^t for t in axes]
    edges=[(i,j) for i,j in combinations(range(12),2)
           if (states[i]^states[j]).bit_count()==4]
    assert len(edges)==30
    neighbors=[{j if i==v else i for i,j in edges if v in (i,j)} for v in range(12)]
    # A triangular face and a Tutte embedding of the remaining vertices.
    face=next((0,j,k) for j,k in combinations(sorted(neighbors[0]),2) if k in neighbors[j])
    M=np.zeros((12,12)); B=np.zeros((12,2))
    triangle=((315,133),(52,526),(578,526))
    for i in range(12):
        if i in face:
            M[i,i]=1
            B[i]=triangle[face.index(i)]
        else:
            M[i,i]=5
            for j in neighbors[i]: M[i,j]=-1
    pts=np.linalg.solve(M,B)
    mask=sum(1<<k for k,pair in enumerate(EDGES) if 0 in pair)
    active=[(i,j) for i,j in edges if not (states[i]^states[j])&mask]
    assert len(active)==6
    for i,j in edges: line(pts[i],pts[j],'#aebfc4',1.65)
    for i,j in active: line(pts[i],pts[j],copper,4.3)
    for i,pt in enumerate(pts):
        dot(pt,13.5,'#ffffff')
        label(pt,str(i%6)+('+' if i<6 else '−'),14,ink,bold=True,anchor='mm')
    label((40,567),'Highlighted edges omit site 0.',18,copper,bold=True)
    label((40,596),'Identifying + and − gives axis pairs  0–4,  1–2,  3–5.',16)

    phi=(1+sqrt(5))/2
    cube=list(product((-1,1),repeat=3))
    solid=list(cube)
    for a,b in product((-1,1),repeat=2):
        solid.extend([(0,a/phi,b*phi),(a/phi,b*phi,0),(b*phi,0,a/phi)])
    xyz=np.array(solid)
    # Orthographic rotation; y is upward before projection.
    t=.38; u=.28
    rotY=np.array([[cos(t),0,sin(t)],[0,1,0],[-sin(t),0,cos(t)]])
    rotX=np.array([[1,0,0],[0,cos(u),-sin(u)],[0,sin(u),cos(u)]])
    rot=rotX@rotY
    def screen(x):
        a,b,c=rot@x
        return np.array((936+124*a,330-124*b)),c
    dodec_edges=[(i,j) for i,j in combinations(range(20),2)
                 if abs(np.linalg.norm(xyz[i]-xyz[j])-2/phi)<1e-8]
    cube_edges=[(i,j) for i,j in combinations(range(8),2)
                if np.linalg.norm(xyz[i]-xyz[j])==2]
    assert len(dodec_edges)==30 and len(cube_edges)==12
    for i,j in sorted(dodec_edges,key=lambda e:sum(screen(xyz[v])[1] for v in e)):
        p,z=screen(xyz[i]);q,w=screen(xyz[j])
        line(p,q,'#8b9ea5' if z+w>0 else '#d9e1e2',2.1)
    for i,j in sorted(cube_edges,key=lambda e:sum(screen(xyz[v])[1] for v in e)):
        p,z=screen(xyz[i]);q,w=screen(xyz[j])
        line(p,q,copper if z+w>0 else '#dba88c',3.8)
    for v in range(20):
        point,z=screen(xyz[v])
        dot(point,4.2 if v<8 else 2.5,copper if v<8 else slate)
    label((664,567),'The three pairs give three commuting half-turns.',18,copper,bold=True)
    label((664,596),'Their mutually perpendicular axes are the cube face normals.',16)
    image.resize((width,height), Image.Resampling.LANCZOS).save(
        Path(__file__).with_name('geometry_check_figure.png'), optimize=True)


if __name__=='__main__':
    main()
