"""An exact right-receiver inverse for the physical neutral flip at height 29."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import csv
import sys

RESULTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESULTS / "chanpak_movable_exact_windows_20261114"))
sys.path.insert(0, str(RESULTS / "metagraph_interacting_blocks_20261129"))
from neutral_flip import CORES, schema, tournament
from replay_independent import attach, g, paths, profile

PERFECT = 2**60 * (2**61 - 1)
LEDGER = RESULTS / "session67_metagraph_enumeration_information_20261026/session67-root/output"


def join(A, B):
    h,f,p,q,s,t,k = A
    j,w,P,Q,S,T,K = B
    return h*j,f*w,p*w+h*P,f*Q+q*j,h*S,t*j,j*k+h*K-h*j+p*Q+s*T


def right_word(y):
    """Profile of a transitive right tail with Q=y at canonical minimal length."""
    n = y.bit_length()
    width = 1 << n
    bits = sum(((y >> i) & 1) << (n-i-1) for i in range(n))
    return 1,width,width-1-bits,y,int(n > 0 and not (y >> (n-1))),y%2,g(y)


def left_count(P, x):
    h, _, _, q, _, t, K = P
    return K + h*(g(x)-1) + q*x + t*(x%2)


def reflection_seeds():
    return [profile(attach(tournament(mask, 6, schema(6)[0]),u,0,0,0,0))
            for mask,u in ((43,57),(50,51),(43,6),(50,12))]


def independent(shifts, e, tail_index=0):
    """shifts specifies independently active copies of the 29-29 exchange."""
    s0,s1,*_ = reflection_seeds()
    selected = [s1 if switch else s0 for switch in shifts]
    R = selected[0]
    for seed in selected[1:]:
        R = join(R, seed)
    j,f,_,q,*_ = R
    y = ((-e * pow(2,-1,j) - q) * pow(f,-1,j)) % j + j*tail_index
    if y:
        R = join(R,right_word(y))
    x = 1+(2*R[3]+e)//j
    assert j*(x-1)-2*R[3] == e and x%2 == 0
    cores = [profile(attach(T,17,0,0,0,0)) for T in CORES]
    a,b = [left_count(join(core,R),x) for core in cores]
    assert b-a == 2*e
    return x,y,(a+b)//2


def possible_inputs(j, e, target=PERFECT, allowed_starts=None):
    """All (X,q,t,K) consistent with elementary count bounds."""
    def q_at(x):
        return (j*(x-1)-e)//2
    def low(x):
        q = q_at(x)
        return 104*j + 132*q + (320*q+225*j)*x
    H = target-e
    if low(2)>H:
        return []
    # low(x)<=target-e has this exact quadratic discriminant.
    linear = 131*j-160*e
    disc = linear**2 + 640*j*(target-38*j+65*e)
    x = (isqrt(disc)-linear)//(320*j)
    x -= x%2
    q=q_at(x)
    margin = H-low(x)
    if margin > 29*j*x + 29*(q+j) + 6*j:
        return []
    residue=margin-29*j*(g(x)-1)
    if not (0<=residue<=29*(q+j)+6*j):
        return []
    t0 = (residue * pow(6,-1,29)) % 29
    out=[]
    ts = range(t0,j+1,29) if allowed_starts is None else (t for t in allowed_starts(j) if t%29==t0)
    for t in ts:
        k=(residue-6*t)//29
        if k%2 and max(1,j-t)<=k<=q+j-t:
            out.append((x,q,t,k))
    return out


def old_tournament(n,mask):
    """Session 67 puts a forward bit at each lexicographic free chord."""
    rows=[0]*n
    free=0
    for i,j in combinations(range(n),2):
        if j==i+1:
            forward=True
        else:
            forward=(mask>>free)&1
            free+=1
        a,b=(i,j) if forward else (j,i)
        rows[a] |= 1<<b
    return rows


def strong(rows):
    n=len(rows)
    for start in (0,n-1):
        seen=1<<start
        while True:
            reached=seen
            for i,neighbors in enumerate(rows):
                if seen>>i&1: reached |= neighbors
            if reached==seen: break
            seen=reached
        if seen+1 != (1<<n): return False
    # The built-in Hamiltonian path reaches every site from its first site.
    return True


def bank(heights):
    out=defaultdict(set)
    counts=Counter()
    for n in range(3,9):
        with (LEDGER/f'nodes_{n}.tsv').open() as f:
            for row in csv.DictReader(f,delimiter='\t'):
                fibre=int(row['tilings_tc'])
                if not any(h%fibre==0 for h in heights): continue
                R=old_tournament(n,int(row['ordinary_representative']))
                if not strong(R): continue
                h=sum(paths(R)[-1])
                if h not in heights: continue
                counts[n,h]+=1
                for u in range(1<<n):
                    out[h].add(profile(attach(R,u,0,0,0,0)))
    print('ordinary strong cores by order and height',sorted(counts.items()))
    return out


def make_decoder(profiles):
    @lru_cache(None)
    def decode(h,q):
        if q==0:
            return {(0,h)}
        if h==1:
            return {(q%2,g(q))}
        out=set()
        bit=q%2
        if q>=bit*h:
            r=(q-bit*h)//2
            for t,k in decode(h,r):
                out.add((bit*h,k+(1-bit)*(r+t)))
        for hs,bank_h in profiles.items():
            if h%hs:continue
            j=h//hs
            for _,f,p,qs,s,ts,ks in bank_h:
                r=q-qs*j
                if r<0 or r%f:continue
                r//=f
                for t,k in decode(j,r):
                    out.add((ts*j,j*ks+hs*k-h+p*r+s*t))
        return out
    return decode


def main():
    seeds=reflection_seeds()
    print('shared-edge seeds',seeds)
    assert seeds[0][:-1]==seeds[1][:-1] and seeds[1][-1]-seeds[0][-1]==4
    assert seeds[2][:-1]==seeds[3][:-1] and seeds[3][-1]-seeds[2][-1]==4
    groups=defaultdict(set)
    for mask in (43,50):
        R=tournament(mask,6,schema(6)[0])
        for u in range(64):
            Z=profile(attach(R,u,0,0,0,0)); groups[Z[:-1]].add(Z[-1])
    assert {p:ks for p,ks in groups.items() if len(ks)>1} == {seeds[0][:-1]:{91,95},seeds[2][:-1]:{91,95}}
    for r in (1,2,3):
        data=[independent([1]*s+[0]*(r-s),1) for s in range(r+1)]
        print('switches',r,'X,Y',data[0][:2],'midpoints',[p[-1] for p in data])
        assert all(data[i+1][2]-data[i][2]==4*29**r for i in range(r))
    candidates={(j,e):a for j in range(1,151,2) for e in (-1,1)
                if (a:=possible_inputs(j,e))}
    print('arithmetic survivors',candidates)
    assert set(candidates)=={(9,1),(51,-1),(51,1)}
    profiles=bank({3,9,17,51})
    decode=make_decoder(profiles)
    for (j,e),args in candidates.items():
        _,q,*_=args[0]
        possibilities=decode(j,q)
        expected={(t,k) for _,_,t,k in args}
        overlap=expected & possibilities
        print('target',j,e,'# (t,K)',len(possibilities),'intersection',overlap)
        if j==9:
            print('height 9, t=2',sorted(k for t,k in possibilities if t==2))
        assert not overlap


if __name__=='__main__':
    main()
