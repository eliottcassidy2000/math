#!/usr/bin/env python3
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt,prod

A=(6,16,2,39,45,7)
B=(48,17,51,23,32,10)
C=(24,21,17,6,8)
D=(2,44,17,53,3,21)

def profile(board):
    n=len(board)
    full=(1<<n)-1
    F=[[0]*n for _ in range(full+1)]
    h=[1]+[0]*full
    for s in range(1,full+1):
        bits=s
        while bits:
            b=bits&-bits
            j=b.bit_length()-1
            r=s^b
            F[s][j]=sum(F[r][i] for i in range(n) if board[i]&b) if r else 1
            h[s]+=F[s][j]
            bits^=b
    rows=[[1]+[0]*full]
    @lru_cache(None)
    def f(t):
        while len(rows)<=t:
            old=rows[-1]
            new=[]
            for s in range(full+1):
                r=s;z=0
                while True:
                    z+=h[r]*old[s^r]
                    if not r:break
                    r=(r-1)&s
                new.append(z)
            rows.append(new)
        return rows[t][full]
    return f

def join(Fs):
    Fs=tuple(Fs)
    @lru_cache(None)
    def f(t):
        return prod(g(t) for g in Fs)
    return f

def leaf(f,pad,j):
    a=pad+j
    @lru_cache(None)
    def v(t):
        if t==0:return 0
        return t**(4-j)*(t**(a+2)*f(t)+t*((t+1)**a*f(t+1)-(t-1)**a*f(t-1)))
    return v

def coeff(mask):
    i=[i for i in range(mask.bit_length()) if mask>>i&1]
    return 1-sum(2 if k-j==1 else 2**(k-j-1) for j,k in combinations(i,2)),mask

def height(f,mask):
    a,b=coeff(mask)
    return a*f(1)+b*f(2)

def all_cross(Fs):
    h=[f(1) for f in Fs];g=[f(2) for f in Fs]
    return all(gcd(x,y)==1 for x in h for y in g)

def prime(x):
    return x>=2 and not any(x%d==0 for d in range(2,isqrt(x)+1))

def main():
    a,b,c,d=map(profile,(A,B,C,D))
    assert [(f(1),f(2),f(3)) for f in (a,b,c,d)][:3]==[(17,224,1449),(19,256,1611),(11,100,465)]
    assert (d(1),d(2))==(23,296)
    for fs,t,h,exits in [
      ((a,b),0,323,(57667,229699,917827)),
      ((a,b,c),3,3553,(45878753,183504353,734006753))]:
        f=join(fs);g=f(2)*2**t;ls=[leaf(f,t,j) for j in (0,2,4)]
        H=tuple(l(1) for l in ls)
        assert f(1)==h and H==exits and H==tuple(h+g*2**j for j in (0,2,4))
        assert all(map(prime,H)) and all_cross(ls)
        print('product center, prime leaves and cross-compatible profiles:',h,[(l(1),l(2)) for l in ls])
    f=join((c,d))
    assert [height(f,m) for m in (116,117,118,84)]==[3428793,3443719,3480403,2483617]
    assert all(prime(height(f,m)) for m in (117,118,84))
    assert all(gcd(height(f,m),height(f,n))==1 for m,n in combinations((116,117,118,84),2))
    def power2(det):
        return det!=0 and abs(det)&(abs(det)-1)==0
    for k in (5,6):
        rows=[coeff(m) for m in range(1<<k)]
        marked=[[j for j in range(i+1,1<<k) if power2(rows[i][0]*rows[j][1]-rows[j][0]*rows[i][1])]
                for i in range(1<<k)]
        sets=[(i,j,z,w) for i,ns in enumerate(marked) for j,z,w in combinations(ns,3)
              if z in marked[j] and w in marked[j] and w in marked[z]]
        assert sets==([(7,13,15,43)] if k==6 else [])
    print('unique dyadic-determinant clique in six ports:',[height(f,m) for m in (7,13,15,43)])
    fs=tuple(leaf(join((a,b,c)),3,j) for j in (0,2,4))
    for round in range(1,4):
        f=join(fs)
        for t in range(64):
            cand=tuple(leaf(f,t,j) for j in (0,2,4))
            vals=[l(1) for l in cand]
            if not all(gcd(x,y)==1 for x,y in combinations(vals,2)):continue
            if not all_cross(cand):continue
            fs=cand
            print('additional recursive step, padding, digit lengths:',round,t,[len(str(x)) for x in vals])
            break
        else:
            raise AssertionError('no continuation for this round')

if __name__=='__main__':main()
