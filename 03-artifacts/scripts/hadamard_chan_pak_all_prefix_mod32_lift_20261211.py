"""Constant-difference lift from the all-prefix mod-16 guard to mod 32."""
from pathlib import Path
from runpy import run_path
from collections import defaultdict

ctx=run_path(str(Path(__file__).with_name(
    'hadamard_chan_pak_all_prefix_mod16_guard_20261211.py')))
maps,terminal,starts=ctx['make']()
_,E16,out16,start16=ctx['automaton'](16)
m=32
n=len(terminal)

def forward(row,b):
    z=bytearray(n)
    for i,x in enumerate(row):
        if x:
            for j in maps[b][i]:
                z[j]=(z[j]+x)%m
    return z
def back(z,b):
    return bytes(sum(z[j] for j in f)%m for f in maps[b])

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
print('spanning row probes',len(B),'pivot updates',len(queue))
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

z=bytes(x%m for x in terminal)
for _ in range(8):
    z=back(z,1)
start=bytes(sum(c*z[i] for i,c in row)%m for row in nz)
states=[start]
index={start:0}
E=[]
V=[]
G=[]
p=[start16]
for k,x in enumerate(states):
    tr=[]
    sign=[]
    V.append(read(x))
    assert V[-1]%16==out16[p[k]]
    for b in (0,1):
        y=act(x,b)
        j=index.get(y)
        if j is None:
            j=len(states)
            index[y]=j
            states.append(y)
            p.append(E16[p[k]][b])
        else:
            assert p[j]==E16[p[k]][b]
        tr.append(j)
        sign.extend((t-s)%m for s,t in zip(x,y))
    E.append(tr)
    G.append(bytes(sign))
assert len(E)==32768

S={0}
for _ in range(10):
    S={j for i in S for j in E[i]}
assert len(S)==890
hit=defaultdict(set)
for i in S:
    hit[G[i]].add(V[i])
A=frozenset(p[i] for i in S if V[i]^16 in hit[G[i]])
assert len(A)==106

sets=[A]
seen={A}
for a in sets:
    assert {out16[x] for x in a}==set(range(1,16,2))
    for b in (0,1):
        y=frozenset(E16[x][b] for x in a)
        if y not in seen:
            seen.add(y)
            sets.append(y)
assert len(seen)==32783
print('mod-32 all-prefix guard verified:',len(S),len(A),len(seen))
