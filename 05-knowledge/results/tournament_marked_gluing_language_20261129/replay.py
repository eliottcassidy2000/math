#!/usr/bin/env python3
from itertools import combinations,permutations
from fractions import Fraction

def make(n,cliques,enabled):
    S=[[] for _ in range(n)]
    nextid=n
    for c in cliques:
        for i in c:S[i].append(nextid)
        nextid+=1
    for i in range(n):
        if len(S[i])%2==0:
            S[i].append(nextid)
            nextid+=1
    # Each start is early, each end is late; pads and shared contacts are middle.
    ends=tuple(range(nextid,nextid+n))
    gates={(i,ends[i]) for i in enabled}
    return [[i]+S[i]+[ends[i]] for i in range(n)],gates,nextid+n

def packs(S,I,n):
    out=[0]*(n+1)
    for a in range(n+1):
        for C in combinations(I,a):
            if all(not set(S[i])&set(S[j]) for i,j in combinations(C,2)):
                out[a]+=1
    return out

def npaths(S,gates):
    def arrow(a,b):return (a<b) != ((min(a,b),max(a,b)) in gates)
    H=[0]*(1<<len(S))
    H[0]=1
    for m in range(1,1<<len(S)):
        H[m]=sum(all(arrow(a,b) for a,b in zip(P,P[1:]))
                 for P in permutations([v for i,v in enumerate(S) if m>>i&1]))
    return H

def supported_cycles(S,gates):
    H=npaths(S,gates)
    # The full logarithm coefficient is the signed set-partition cumulant.
    # F-1 powers use disjoint/nonempty ordered subsets of each bit mask.
    f=[0]+H[1:]
    u=[1]+[0]*(len(H)-1);c=Fraction()
    for k in range(1,len(S)+1):
        v=[0]*len(H)
        for m in range(1,len(H)):
            q=m
            while q:
                v[m]+=u[m^q]*f[q]
                q=(q-1)&m
        u=v
        c+=Fraction((-1)**(k+1)*u[-1],k)
    return c/2

def parity_chart(k,flux):
    rows=[]
    for i in range(k):
        e=flux if i==k-1 else 0
        for x in (0,1):rows.append({i:x,(i+1)%k:x^e})
    bad=[]
    for i,j in combinations(range(2*k),2):
        if i//2==j//2 or any(v in rows[j] and rows[i][v]!=rows[j][v] for v in rows[i]):
            bad.append((i,j))
    return bad

def main():
    for k in range(3,7):
        marks=range(2*k);profile=[]
        for flux in (0,1):
            G=parity_chart(k,flux)
            S,gates,N=make(2*k,G,marks)
            assert len(G)==3*k and N==7*k
            out=packs(S,marks,2*k)[:k+1]
            for i in marks:
                off=gates-{(i,S[i][-1])}
                assert supported_cycles(S[i],gates)==1
                assert supported_cycles(S[i],off)==0
            profile.append(out)
            print('contacts, holonomy, vertices, marked packing coefficients:', k,flux,N,out)
        assert profile[0][:-1]==profile[1][:-1] and profile[0][-1]==2 and profile[1][-1]==0
    S,gates,N=make(3,[(0,1,2)],range(3))
    assert N==7 and packs(S,range(3),3)==[1,3,0,0]
    print('one shared contact for three mutually exclusive marks:',N)
    for gates,S,score,want in [
        ({(0,4),(2,5)},[[0,1,4],[2,3,5]],[1,2,2,2,4,4],[1,2,1]),
        ({(0,3),(1,5)},[[0,2,3],[1,2,5]],[1,1,3,3,3,4],[1,2,0])]:
        arrow=lambda a,b:(a<b)!=((min(a,b),max(a,b)) in gates)
        assert sorted(sum(arrow(a,b) for b in range(6) if a!=b) for a in range(6))==score
        assert npaths(list(range(6)),gates)[-1]==23
        assert all(npaths(row,gates)[-1]==3 for row in S)
        assert packs(S,range(2),2)==want
        cycles={k:[U for U in combinations(range(6),k) for P in permutations(U[1:])
                   if all(arrow(a,b) for a,b in zip((U[0],)+P,P+(U[0],)))]
                for k in (3,5)}
        assert [len(cycles[k]) for k in (3,5)]==[5,4]
        assert sum(set(a).isdisjoint(b) for a,b in combinations(cycles[3],2))==1
        print('actual height 23, score list and marked pack coefficients:',score,want)
if __name__=='__main__':
    main()
