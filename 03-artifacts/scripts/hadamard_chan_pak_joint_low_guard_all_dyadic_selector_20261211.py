"""Joint all-prefix mod-32 and odd-derivative guard certificate."""
from pathlib import Path
from runpy import run_path
from collections import defaultdict

p=Path(__file__).with_name('hadamard_chan_pak_all_prefix_mod32_lift_20261211.py')
old=run_path(str(p))
E,V,G,P=map(old.__getitem__,('E','V','G','p'))
E16,out16=old['E16'],old['out16']
M=32768
n16=1024
maps,terminal,starts=old['maps'],old['terminal'],old['starts']
m=64
n=len(terminal)

def forward(row,b):
    z=bytearray(n)
    for i,x in enumerate(row):
        if x:
            for j in maps[b][i]:
                z[j]=(z[j]+x)%m
    return z

pivot=[None]*n
queue=[]
def insert(row):
    z=bytearray(row)
    for i in range(n):
        if not z[i]:
            continue
        v=z[i]&-z[i]
        h=pivot[i]
        if h is None or v<h[i]:
            unit=pow(z[i]//v,-1,m)
            for j in range(i,n):
                z[j]=z[j]*unit %m
            pivot[i]=bytes(z)
            queue.append(pivot[i])
            if h is None:
                return
            z=bytearray(h)
            h=pivot[i]
        assert z[i]%h[i]==0
        f=z[i]//h[i]
        for j in range(i,n):
            z[j]=(z[j]-f*h[j])%m

e=bytearray(n)
for i in starts:
    e[i]=1
insert(e)
for row in queue:
    insert(forward(row,0))
    insert(forward(row,1))
I=[i for i in range(n) if pivot[i] is not None]
B=[pivot[i] for i in I]
nz=[[(i,x) for i,x in enumerate(z) if x] for z in B]
def coordinates(row):
    z=bytearray(row)
    c=[]
    for k,i in enumerate(I):
        assert z[i]%B[k][i]==0
        f=z[i]//B[k][i]
        if f:
            c.append((k,f))
            for j,x in nz[k]:
                z[j]=(z[j]-f*x)%m
    assert not any(z)
    return c

U=coordinates(e)
L=[[coordinates(forward(row,b)) for row in B] for b in (0,1)]
def act(x,b):
    return bytes(sum(c*x[i] for i,c in f)%m for f in L[b])
def read(x):
    return sum(c*x[i] for i,c in U)%m
Z=bytes(sum(c*terminal[i] for i,c in row)%m for row in nz)
def run(w):
    z=Z
    for b in reversed(w):
        z=act(z,b)
    return z

D=[]
ind={}
def label(x):
    if x not in ind:
        ind[x]=len(D)
        D.append(x)
    return ind[x]
S=set()
for g in [(1,1),(1,0)]:
    for r in (8,9):
        x=run(g+(0,)*r+(1,)*(32-r))
        y=run(g+(0,)*(r+2)+(1,)*(30-r))
        f=label(bytes((b-a)%m for a,b in zip(x,y)))
        k=0
        for b in reversed(g+(0,)*r+(1,)*((32-r-8)%8)):
            k=E[k][b]
        assert V[k]==read(x)%32
        S.add((k,f))
Ed=[]
dv=[]
for x in D:
    Ed.append([label(act(x,b)) for b in (0,1)])
    dv.append(read(x))
assert Ed==[[2,0],[3,1],[3,0],[2,1]] and dv==[0,32,32,0]

for _ in range(10):
    S={(E[k][b],Ed[f][b]) for k,f in S for b in (0,1)}
assert len(S)==3256
marks=defaultdict(set)
for k,f in S:
    marks[G[k],f].add(V[k])
A=frozenset((P[k],f) for k,f in S if V[k]^16 in marks[G[k],f])
assert len(A)==484
states=[A]
seen={A}
for a in states:
    assert {out16[j] for j,f in a if dv[f]==32}==set(range(1,16,2))
    for b in (0,1):
        z=frozenset((E16[j][b],Ed[f][b]) for j,f in a)
        if z not in seen:
            seen.add(z)
            states.append(z)
assert len(seen)==32783
print('all-prefix joint residue and derivative guard verified')
