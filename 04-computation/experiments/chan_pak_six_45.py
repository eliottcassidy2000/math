"""The two cyclic sixes and the complete inverse for g=45^r,f=432^r."""
from collections import defaultdict
from itertools import product
from functools import reduce
from operator import xor
from chan_pak_six_29 import canonical, components, profile, concat


def cycles(sign):
    # H_i at 2i, L_{-i} at 2i+1
    h=lambda i: 2*(i%3)
    l=lambda i: 2*((-i)%3)+1
    a=[0]*6
    for i in range(3):
        a[h(i)]=(1<<h(i+1)) | (1<<l(i-1)) | (1<<l(i+1))
        a[l(i)]=(1<<l(i+sign)) | (1<<h(i))
    return tuple(a)


def valuation(n,p):
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e


def classify():
    alphabet = [cycles(1),cycles(-1)]
    scope = {a:k for a,k in components() if 45**6%k[0]==432**6%k[1]==0}
    costs={}
    for g,f in scope.values():
        costs[g,f]=4*valuation(f,2)-12*valuation(g,3)+9*valuation(f,3)-19*valuation(g,5)
    assert costs == {(1,2):4,(3,12):5,(5,32):1,(15,108):4,
                     (15,216):8,(27,288):2,(45,432):0}
    assert {canonical(a) for a in alphabet}=={a for a,k in scope.items() if k==(45,432)}
    allp=defaultdict(set)
    for a,m in product(alphabet,range(64)):
        g,f,p,q,s,t,e=profile(a,m)
        assert g==45 and f==432 and p%3==q%3==(-s)%3==(-t)%3
        allp[p,q].add((s,t,m.bit_count(),e))
    assert len(allp)==len({(p%5,q%48) for p,q in allp})==28
    assert all(len({z[:3] for z in vs})==1 for vs in allp.values())
    assert {k:{z[-1] for z in vs} for k,vs in allp.items() if len(vs)>1}=={
        (129,258):{20,22,24,28,30},(258,129):{134,136,138,142,144},
        (187,187):{64,70,72},(200,200):{64,70,72},
        (186,186):{66,72},(201,201):{66,72}}
    for a in alphabet:
        for base in (0,63,21,42):
            masks=[base^(3<<(2*i)) for i in range(3)]
            seq=[profile(a,m) for m in masks]
            if base==0:
                assert [v[-1] for v in seq]==([28,22,20] if a==alphabet[0] else [30,24,24])
            key=seq[0][2:4]
            assert all(v[2:4]==key for v in seq)
            full={profile(a,m)[-1] for m in range(64) if profile(a,m)[2:4]==key}
            assert {v[-1] for v in seq}==full
            for off in range(1,64,2):
                assert len({reduce(xor,(j+off+1 for j in range(6) if m>>j&1),0)
                            for m in masks})==1
    print('Costs', costs, 'Digit pairs',len(allp))


def sumset(d,e):
    return {a+b for a,b in product(d,e)}


def examples():
    u={0,1,2,4,5}
    v={0,3,4}
    w={0,1,4}
    assert sumset(u,u)==set(range(11)) and sumset(u,v)==set(range(10))
    assert sumset(sumset(w,w),sumset(v,v))==set(range(17))
    alpha=[profile(cycles(sign),3<<(2*i)) for sign,i in product([1,-1],range(3))]
    h=[concat((a,b)) for a,b in product(alpha,repeat=2)]
    assert len({v[:6] for v in h})==1
    assert sorted({v[-1] for v in h})==[min(v[-1] for v in h)+90*i for i in range(11)]
    print('Two-tile complete interval OK')


if __name__=='__main__':
    classify()
    examples()
