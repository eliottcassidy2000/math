"""Uniform ternary derivative guard for the physical +2 count dial."""
from pathlib import Path
from runpy import run_path
old=run_path(str(Path(__file__).with_name('hadamard_chan_pak_all_prefix_mod16_guard_20261211.py')))
maps,terminal,starts=old['make']()

def act(z,b):
    return bytes(sum(z[j] for j in row)%9 for row in maps[b])
def run(w):
    z=bytes(x%9 for x in terminal)
    for b in reversed(w):
        z=act(z,b)
    return z
raw=[]
index={}
def add(x,y):
    k=x+y
    if k not in index:
        index[k]=len(raw)
        raw.append((x,y))
    return index[k]
start=[]
for g in ((1,1),(1,0)):
    for r in (8,9):
        x=run(g+(0,)*r+(1,)*(48-r))
        z=run(g+(0,)*(r+2)+(1,)*(46-r))
        start.append(add(bytes(v%3 for v in x),bytes((v-u)%9 for u,v in zip(x,z))))
E=[]
out=[]
for x,y in raw:
    out.append((sum(x[i] for i in starts)%3,sum(y[i] for i in starts)%9))
    E.append([add(bytes(t%3 for t in act(x,b)),act(y,b)) for b in (0,1)])
assert len(E)==5832
p=out[:]
n=0
while True:
    ix={}
    q=[]
    for i,(a,b) in enumerate(E):
        k=(p[i],p[a],p[b])
        q.append(ix.setdefault(k,len(ix)))
    p=q
    if n==len(ix):
        break
    n=len(ix)
assert n==648
J=[None]*n
v=[None]*n
for i,(a,b) in enumerate(E):
    J[p[i]]=(p[a],p[b])
    v[p[i]]=out[i]
def move(S,b):
    return frozenset(J[x][b] for x in S)
def expand(k):
    S=frozenset(p[i] for i in start)
    for _ in range(k):
        S=move(S,0)|move(S,1)
    return S
def classes(S):
    return {v[x][0] for x in S if v[x][1] in (3,6)}
S=expand(3)
assert len(S)==26
Q=[S]
seen={S}
for s in Q:
    assert classes(s)=={0,1,2}
    for b in (0,1):
        t=move(s,b)
        if t not in seen:
            seen.add(t)
            Q.append(t)
assert len(seen)==649
S=expand(2)
for b in reversed('ABBAA'):
    S=move(S,b=='B')
assert classes(S)=={0,2}
print('Uniform three-letter ternary guard verified:',len(Q))
