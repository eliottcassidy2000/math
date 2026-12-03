"""Finite arithmetic and incidence checks for the shared solid edits."""
import argparse
from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, isqrt
from pathlib import Path


def tetra(a):
    return comb(a+2, 3)


def octa(a):
    return (2*a**3+a)//3


def four_tetra_holes(cap):
    layer = 1
    mask = (1 << (cap+1))-1
    terms = []
    a = 0
    while tetra(a) <= cap:
        terms.append(tetra(a))
        a += 1
    for _ in range(4):
        next_layer = 0
        for term in terms:
            next_layer |= layer << term
        layer = next_layer & mask
    # Read bits from bytes to avoid repeated huge shifts.
    bits = layer.to_bytes((cap+8)//8, 'little')
    return [j for j in range(cap+1) if not (bits[j//8] >> (j%8)) & 1]


def arithmetic():
    for a in range(1,301):
        t,b,c = 1+8*octa(a)-octa(2*a), 8*tetra(a)-tetra(2*a), octa(a+1)-octa(a)
        assert (t,b,c)==(2*a+1, 2*a*(a+1), 2*a*(a+1)+1)
        assert t*t+b*b==c*c
        ico = lambda q: q+5*q*q*(q-1)//2
        dod = lambda q: q+9*q*q*(q-1)//2
        assert 9*ico(a)-5*dod(a)==4*a
        assert 3*octa(a)-2*a**3==a
    holes=four_tetra_holes(343867)
    assert len(holes)==241 and max(holes)==343867
    assert not any(isqrt(2*n+1)**2==2*n+1 for n in holes)
    for a in (1,2,7):
        print('Berggren', a, 'degree', a*(a+1)+1,
              'triple', (2*a+1,2*a*(a+1),2*a*(a+1)+1))
    lo,hi=Fraction(18458,10000),Fraction(18459,10000)
    def slack(r,j):
        return (8-j+j*r)**3 - 49*(8-j+j*r**3)
    assert all(slack(lo,j)>0 for j in range(9))
    assert slack(hi,2)<0 and all(slack(hi,j)>0 for j in range(9) if j!=2)
    for n, back, count in ((4,{(0,3)},5), (7,{(0,2),(0,3),(0,5),(0,6),(1,3)},35)):
        def arc(x,y):
            return (x < y) != ((min(x,y),max(x,y)) in back)
        assert sum(all(arc(x,y) for x,y in zip(w,w[1:])) for w in permutations(range(n)))==count
    for a in range(3,51):
        for h in [[0]*8,[1,-1]*4,[2,-1,-1,0,0,0,0,0]]:
            r=sum(octa(a+i) for i in h)-octa(2*a)
            assert 3*r==6*a*(1+sum(i*i for i in h))+2*sum(i**3 for i in h)
    assert octa(2*40)+80==8*octa(40)
    print('No four-tetrahedral hole in the certified interval is a Berggren even leg.')


def affine_repairs():
    templates = [
        (5,0,(8,6,6,3,3,1,1),(0,0,0,0,0,1,-1)),
        (7,0,(11,11,4,2,2,1,1),(0,0,0,1,-1,0,0)),
        (9,0,(15,12,7,7,3,2,2),(0,0,0,0,0,1,-1)),
        (9,3,(15,12,8,5,4,3,1),(5,4,3,1,1,1,1)),
        (9,6,(15,12,8,5,4,3,1),(10,8,5,4,3,2,0)),
    ]
    for q,b,r,s in templates:
        for k in range(1 if b==0 else 0,8):
            idx=[a*k+d for a,d in zip(r,s)]
            assert min(idx)>=0 and sum(map(octa,idx))==8*octa(q*k+b)
    assert sum(any(a%p==0 for p in (3,5,7)) for a in range(105))==57
    for k in range(1,9):
        for u in range(-k,k+1):
            for v in range(-k,k+1):
                h=[u*i+v*j for i,j in zip((3,2,1,1),(-3,2,4,1))]
                left=[5*k+sign*x for x in h for sign in (-1,1)]
                right=[8*k,6*k-5*v,6*k+5*v,3*k-5*u,3*k+5*u,k-1,k+1]
                assert sum(map(octa,left))==sum(map(octa,right))
    print('Five affine templates and the three-parameter pair repair verified.')


def templates():
    path = Path(__file__).with_name('diagonal_affine.txt')
    for line in path.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        q_text,b_text,*coeffs = line.split()
        q,b = int(q_text),int(b_text)
        data = [tuple(map(int, item.split('/'))) for item in coeffs]
        yield q,b,data


def orientations(q, b, data):
    yield q,b,data
    yield q,q-b,[(r,r-s) for r,s in data]


def diagonal_repair(a, tables):
    if a < 1:
        raise ValueError('The input index must be positive.')
    if a == 1:
        return [2,1,1]
    for q,b,terms in tables:
        k, rem = divmod(a-b,q)
        if k < 0 or rem:
            continue
        indices = [r*k+s for r,s in terms]
        if min(indices) >= 0:
            return [x for x in indices if x]
    raise ValueError(f'No applicable identity at {a}')


def diagonal_certificate():
    period = 2160
    covered = set()
    tables = []
    for q,b,data in templates():
        assert period % q == 0 and 0 <= b <= q//2 and 1 <= len(data) <= 7
        # Four distinct k prove equality of the cubic polynomials.
        for k in range(4):
            assert sum(octa(r*k+s) for r,s in data) == 8*octa(q*k+b)
        for q,residue,terms in orientations(q,b,data):
            assert all(r>0 and r+s>=0 for r,s in terms)
            tables.append((q,residue,terms))
            covered.update(i for i in range(period) if i%q==residue%q)
    assert len(covered)==period
    for a in range(1,period+1):
        indices = diagonal_repair(a,tables)
        assert len(indices)<=7 and sum(map(octa,indices))==8*octa(a)
    print('Affine diagonal residue coverage:', len(covered), 'of', period)


def cover():
    # Dodecahedron G(10,2), and all boundary pentagons in its defining embedding.
    outer=lambda i:i%10
    inner=lambda i:10+i%10
    graph=[set() for _ in range(20)]
    faces=[[outer(i),outer(i+1),outer(i+2),inner(i+2),inner(i)] for i in range(10)]
    faces += [[inner(i+j) for j in range(0,10,2)] for i in (0,1)]
    edges=defaultdict(list)
    for k,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):
            graph[a].add(b)
            graph[b].add(a)
            edges[tuple(sorted((a,b)))].append(k)
    assert all(len(x)==3 for x in graph) and all(len(v)==2 for v in edges.values())
    antipode=lambda a: (a//10)*10+(a+5)%10
    for v in range(20):
        dist={v:0}
        todo=deque([v])
        while todo:
            w=todo.popleft()
            for x in graph[w]:
                if x not in dist:
                    dist[x]=dist[w]+1
                    todo.append(x)
        assert [i for i in dist if dist[i]>=5]==[antipode(v)]
    face_key={frozenset(f):i for i,f in enumerate(faces)}
    af=[face_key[frozenset(map(antipode,f))] for f in faces]
    dual_quotient={tuple(sorted((min(a,af[a]),min(b,af[b])))) for a,b in edges.values()}
    reps=sorted({min(a,b) for a,b in enumerate(af)})
    assert dual_quotient==set(combinations(reps,2)) and len(reps)==6
    project=lambda a: (a//10)*5+a%5
    quotient = {tuple(sorted(map(project,e))) for e in edges}
    assert len(quotient)==15
    print('Dodecahedral antipodes quotient to Petersen; the dual quotient is K6.')
    for n in (350,700):
        assert [d for d in range(1,n//25+1) if (n//25)%d==0 and d%5==1]==[1]


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repair',type=int,help='return at most seven indices whose octahedral values sum to eight copies')
    args = parser.parse_args()
    if args.repair is not None:
        tables = [oriented for q,b,data in templates() for oriented in orientations(q,b,data)]
        indices = diagonal_repair(args.repair,tables)
        assert len(indices)<=7 and sum(map(octa,indices))==8*octa(args.repair)
        print('Replacement indices:', *indices)
    else:
        arithmetic()
        affine_repairs()
        diagonal_certificate()
        cover()
