"""All strong pure-symmetric candidates: use one Hamiltonian cycle as coordinate frame."""
from itertools import combinations, product
from sys import argv

def candidates(n):
    edges=tuple(combinations(range(n),2))
    forced={(i,i+1):1 for i in range(n-1)}
    forced[0,n-1]=0
    rem=set(edges)
    units=[]; base={}
    while rem:
        edge=min(rem)
        unit={edge:0}; todo=[edge]
        for i,j in todo:
            for a,b,e in (((i+2)%n,(j+2)%n,0),(n-1-i,n-1-j,1)):
                d=a>b
                key=(b,a) if d else (a,b)
                v=unit[i,j]^e^d
                if key in unit:
                    if unit[key]!=v:return
                else:unit[key]=v;todo.append(key)
        rem.difference_update(unit)
        v={forced[k]^b for k,b in unit.items() if k in forced}
        if len(v)==2:return
        if v:
            twist=v.pop();base.update({k:b^twist for k,b in unit.items()})
        else:units.append(unit)
    for word in product((0,1),repeat=len(units)):
        orient=base.copy()
        for unit,t in zip(units,word):orient.update({k:b^t for k,b in unit.items()})
        out=[0]*n
        for (i,j),bit in orient.items():
            if bit:out[i]|=1<<j
            else:out[j]|=1<<i
        yield tuple(out)

def nonsymmetric(out):
    """Find a Hamiltonian path with no order-reversing anti-automorphism."""
    n=len(out);p=[0]*n
    def check():
        for i in range(n):
            for j in range(i+1,n):
                if (out[p[i]]>>p[j]&1)!=(out[p[n-1-j]]>>p[n-1-i]&1):
                    return tuple(p)
        return None
    def walk(i,rem,avail):
        if not rem:return check()
        while avail:
            l=avail&-avail;avail^=l
            v=l.bit_length()-1;p[i]=v
            ans=walk(i+1,rem^l,out[v]&rem)
            if ans is not None:return ans
        return None
    return walk(0,(1<<n)-1,(1<<n)-1)

if __name__=="__main__":
    # Orders with 4|n should have no candidate: the rotation +2 has even order.
    for n in range(3,1+(int(argv[1]) if len(argv)>1 else 23)):
        seen=[];total=0
        for a in candidates(n):
            total+=1
            bad=nonsymmetric(a)
            if bad is None:seen.append(a)
        print(n,"candidates",total,"all paths symmetric",len(seen),flush=True)
        assert bool(seen)==(n in (3,5))
        if n==5:
            assert len(seen)==2 and all(row.bit_count()==2 for a in seen for row in a)
            # Two displayed circulant step sets are carried to each other by i -> 2i.
            a,b=seen
            assert all((a[i]>>j&1)==(b[2*i%5]>>(2*j%5)&1) for i in range(n) for j in range(n))
