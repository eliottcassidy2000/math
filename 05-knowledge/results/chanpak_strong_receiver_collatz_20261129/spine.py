"""All width/row/module choices of the descending spine gate with at most 63 cycles."""
from collections import Counter
from functools import cache
from math import comb
import sys
from gate import HERE, CLASSES, E, cases
sys.path.insert(0,str(HERE.parent/'chanpak_1755_schoenfeld_torsion_20261129'))
from fork_modules import covers
from join_receivers import reaches_all

BOUND=63


@cache
def h(n):
    return 1 if n<3 else h(n-1)+h(n-2)+h(n-3)


@cache
def W(n,q):
    if n==0: return 1
    return q*(W(n-1,q)+2*sum(W(n-k,q) for k in range(3,n+1,2)))


def runs(s):
    out=[]
    i=0
    while s:
        if not (s&1):
            i+=1; s>>=1
            continue
        j=i
        while s&1:
            s>>=1; i+=1
        out.append((j,i-j))
    return out


def starts(n,i):
    if n==1: return 1
    return h(n-1-i) if i else sum(h(j) for j in range(n-2))


@cache
def both(n,i,j):
    if n==1: return 1
    if i==n-1: return int(j==0)
    if i: return starts(n-i-1,n-1-j) if j>i else 0
    return starts(n-1,n-1-j)-both(n-1,0,j-1) if j else 0


@cache
def base_coeff(b):
    top=(1<<b)-1
    D=[q*W(b,q) for q in range(1,7)]
    Aa=[[0]*b for _ in D]; Cc=[[0]*b for _ in D]
    cut=[[[0]*b for _ in range(b)] for _ in D]
    for s in range(1,top+1):
        block=runs(s); outside=runs(top^s); left,l=block[0]; right,r=block[-1]
        middle=1
        for _,k in block[1:-1]: middle*=h(k)
        for q in range(1,7):
            others=1
            for _,k in outside:
                others*=W(k,q)
            for i in range(l):
                for j in range(r):
                    count=(both(l,i,j) if len(block)==1 else
                           starts(l,i)*middle*starts(r,r-1-j))
                    a=q*others*count
                    Aa[q-1][left+i]+=a
                    Cc[q-1][left+i]+= -a if s.bit_count()%2 else a
                    if s.bit_count()%2==0:
                        cut[q-1][left+i][right+j]+=2*a
    return D,Aa,Cc,cut


@cache
def gate_op(b,mask):
    if b<=11:
        D,A,C,cross=base_coeff(b)
        inn=[i for i in range(b) if mask>>i&1]; out=[i for i in range(b) if not mask>>i&1]
        op=[]
        for t,d in enumerate(D):
            a=sum(A[t][i] for i in inn); c=sum(C[t][i] for i in inn)
            d+=sum(cross[t][i][j] for i in inn for j in out)
            op.append((c,d-a-c,a))
        return op
    l=b-9
    assert mask % (1<<l)==0
    tail=mask>>l
    base=gate_op(9,tail); one=gate_op(10,2*tail); two=gate_op(11,4*tail)
    op=[]
    for q,(u,v,w) in enumerate(zip(base,one,two),1):
        odd=sum(W(l-k,q) for k in range(1,l+1,2))
        even=sum(W(l-k,q) for k in range(2,l+1,2))
        op.append(tuple(W(l,q)*a+odd*(b1-q*a)+even*(c-q*b1) for a,b1,c in zip(u,v,w)))
    return op


def component_profiles():
    result=set()
    for n in range(3,9):
        for line in (CLASSES/f'classes{n}.rows').read_text().splitlines():
            rows=tuple(map(int,line.split()))
            rev=tuple(((1<<n)-1)^(1<<i)^r for i,r in enumerate(rows))
            if not(reaches_all(rows) and reaches_all(rev)): continue
            # The repository Hamilton counts for all representatives in this order
            # can also be obtained by this small one-pass subset recurrence.
            @cache
            def paths(s,i):
                if s==1<<i:return 1
                return sum(paths(s^(1<<i),j) for j in range(n) if s&rows[i]&(1<<j))
            hc=sum(paths((1<<n)-1,i) for i in range(n)); paths.cache_clear()
            if hc>BOUND:continue
            cover=covers(rows)
            vals=tuple(sum(comb(q,k)*v for k,v in enumerate(cover,1) if k<=q) for q in range(8))
            assert vals[1]==hc
            result.add((n,vals))
    return sorted(result)


def fills(components):
    # Retain total nontrivial order and the exact color vector. Interleaving
    # singleton components or permuting strong factors has the same evaluations.
    triples=set()
    def visit(n,w,i):
        triples.add((n,w))
        for k in range(i,len(components)):
            sz,vec=components[k]
            if w[1]*vec[1]<=BOUND:
                visit(n+sz,tuple(a*b for a,b in zip(w,vec)),k)
    visit(0,(1,)*8,0)
    return sorted(triples)


def masks(weights):
    chosen=[(0,0)]
    for i,z in enumerate(weights):
        chosen+= [(s+z,m|(1<<i)) for s,m in chosen if s+z<=BOUND]
    return [(z,m) for z,m in chosen if z]


@cache
def dual(words):
    return tuple(sum((-1)**(r-j)*comb(r,j)*words[r-1] for r in range(j,7)) for j in range(1,7))


def add_singletons(values, count):
    return tuple(q**count * value for q, value in enumerate(values))


def compare():
    comps=component_profiles(); states=fills(comps)
    charts=cases(); passes=hits=0; counts=Counter(); best=None
    for b in range(1,max(c[4] for c in charts)-1):
        weights=tuple(starts(b,i) for i in range(b))
        for count,mask in masks(weights):
            op=gate_op(b,mask)
            for i,c in enumerate(charts):
                m=c[4]-b-1
                if m<1:continue
                forms=(dual(tuple(c[8:14])),dual(tuple(c[14:20])))
                for sz,values in states:
                    cycles=count*values[1]
                    if sz>m or cycles>BOUND or cycles%c[7]!=c[6]:continue
                    passes+=1;counts[i]+=1
                    v=add_singletons(values,m-sz)
                    wq=[sum(k*v[q+d-1] for d,k in enumerate(row)) for q,row in enumerate(op,1)]
                    a,bh=(sum(x*y for x,y in zip(f,wq)) for f in forms)
                    delta=max(abs(a-(E-c[5])),abs(bh-(E+c[5])))
                    if best is None or delta<best[0]:best=(delta,i,b,mask,sz,values,cycles,a,bh)
                    hits+=delta==0
    print("component profiles",len(comps),"ordered-join evaluations",len(states))
    print("cases represented",len(counts),"tested cycle-qualified profiles",passes,"exact hits",hits)
    print("closest",best)


if __name__=='__main__':
    compare()
