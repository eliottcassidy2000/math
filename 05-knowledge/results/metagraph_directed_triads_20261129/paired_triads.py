"""Independently recover six converse classes and the signs of their black arrows."""
from collections import Counter
from itertools import combinations
from all_even import increasing

def check(n,examples,expected):
    es=tuple((i,j) for i,j in combinations(range(n),2) if j-i>1)
    ix={e:i for i,e in enumerate(es)}
    r=tuple(ix[n-1-j,n-1-i] for i,j in es)
    bits=tuple(i for i,j in enumerate(r) if i==j)
    full=(1<<len(es))-1
    longest=1<<ix[0,n-1]
    def refl(t):
        return sum(1<<r[i] for i in range(len(es)) if t>>i&1)
    def enumerate_paths(t):
        a=increasing(n,(e for i,e in enumerate(es) if t>>i&1))
        def walk(p,left,av):
            if not left:
                yield sum(1<<k for k,(i,j) in enumerate(es) if not a[p[i]]>>p[j]&1)
            while av:
                bit=av&-av;av^=bit;v=bit.bit_length()-1
                yield from walk(p+(v,),left^bit,a[v]&left)
        return Counter(walk((),(1<<n)-1,(1<<n)-1))
    ids={};groups={}
    for t in {x for t in examples for x in (t,t^full,refl(t),refl(t^full))}:
        if t in ids:continue
        C=enumerate_paths(t)
        j=min(C);groups[j]=C
        ids.update({x:j for x in C})
    assert len(groups)==6
    classes={t:tuple(sorted((t,ids[refl(t)]))) for t in groups}
    assert all(a!=b for a,b in classes.values())
    arrows=Counter()
    signed=[]
    for u in groups:
        for t in groups[u]:
            if t & longest or t^full not in ids or refl(t)<t:continue
            assert refl(t)!=t
            v=ids[t^full]; U=classes[u];V=classes[v]
            s=(u!=U[0])^(v!=V[0])
            arrows[U[0],V[0],s]+=1
    for t in examples:
        if t&longest:t^=full
        u,v=ids[t],ids[t^full]; U=classes[u];V=classes[v]
        signed.append((U[0],V[0],(u!=U[0])^(v!=V[0])))
    assert all(signed[i][1]==signed[(i+1)%3][0] for i in range(3))
    assert sum(s for _,_,s in signed)%2==1
    assert {e:m for e,m in arrows.items() if e[0]!=e[1]}=={e:1 for e in signed}
    if n==6: assert [arrows[u,u,s] for (u,_,_),s in zip(signed,(False,True,True))]==[1,1,1]
    else: assert not any(u==v for u,v,_ in arrows)
    one=[len(groups[u]) for u,_,_ in signed]
    assert one==expected
    vectors=[]
    for t in examples:
        if t&longest:t^=full
        vectors.append(tuple(t>>i&1 for i in bits))
    assert len(set(vectors))==1
    print(n,'one-side masses',one,'arrows and sheet flips',signed,'fixed vectors',vectors[0])
    if n==6:
        # Lift one lap; repeat to see all six distinct classes.
        path=[signed[0][0]]
        for u, v, s in signed*2:
            i=classes[path[-1]].index(path[-1])
            assert classes[path[-1]][0]==u
            path.append(classes[v][i^s])
        assert path[0]==path[-1] and len(set(path[:-1]))==6
        print('lift:',path)

if __name__=='__main__':
    check(6,(242,10,9),[15,31,19])
    check(7,(302,8525,5850),[73,103,115])
    check(8,(188206,92446,179168),[233,285,345])
