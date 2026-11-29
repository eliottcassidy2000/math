"""Complete unrestricted unit-gain classification for the fixed switch on the four-site tail."""
from functools import cache
from itertools import permutations

from rooted_crossing import E, TAIL, TAIL_PORT, TAIL_SWITCH, all_starts, tournament
from unroot import unrestricted


def tri(init,n):
    a,b,c=init
    for _ in range(n):
        a,b,c=b,c,a+b+c
    return a


@cache
def h(n): return tri((1,1,1),n)


@cache
def end_high(n): return tri((0,1,0),n)


@cache
def earlier(n): return tri((0,1,2),n)


@cache
def colored(n):
    return 1 if n==0 else sum(h(k)*colored(n-k) for k in range(1,n+1))


def value(l,m):
    return unrestricted(l,m) if l else sum(all_starts(tournament(0,m)))


@cache
def small_interface(width,m):
    # m is relative to the first site following the extra prefix.
    return tuple(value(width+q,m<<q) for q in range(3))


def base(l):
    return tri(small_interface(0,1<<TAIL_SWITCH),l)-tri(small_interface(0,0),l)


def subsets(weights):
    out=[(0,0)]
    for i,w in weights:
        out += [(s+w,m | (1<<i)) for s,m in out]
    return out


def finite_cases(l):
    s=l+TAIL_SWITCH
    d=base(l)
    sites=[i for i in range(l) if h(i)*colored(l-i-1)<=d+2]
    sites += [l+i for i in range(len(TAIL)) if i!=TAIL_SWITCH]
    weights=[(i,d-value(l,(1<<s)|(1<<i))+value(l,1<<i)) for i in sites]
    cut=len(weights)//2
    by_sum={}
    for v,m in subsets(weights[:cut]):
        by_sum.setdefault(v,[]).append(m)
    cases=[]
    for v,m in subsets(weights[cut:]):
        for gain in (-2,2):
            for p in by_sum.get(d-gain-v,[]):
                mask=p|m
                low=value(l,mask)
                assert value(l,mask|(1<<s))==low+gain
                cases.append((l,mask,gain,low))
    return sorted(cases)


def stabilize():
    def bound(i,t):
        return h(i)*colored(t-1)-base(i+t)
    assert min(bound(i,t) for i in range(3) for t in (17,18,19))>2
    assert min(bound(i,16) for i in (3,4,5))>2
    # Four more prefix vertices before the retained final fifteen start the
    # three-column sign test at lengths 19,20,21.
    width=15
    s=width+TAIL_SWITCH
    d=tuple(base(l) for l in (19,20,21))
    states=[d]
    for i in range(width+len(TAIL)):
        if i==s: continue
        off=small_interface(width,1<<i)
        on=small_interface(width,(1<<i)|(1<<s))
        w=tuple(d[j]+tri(off,j+4)-tri(on,j+4) for j in range(3))
        states += [tuple(a-b for a,b in zip(v,w)) for v in states]
    positive=sum(min(v)>2 for v in states)
    negative=sum(max(v)<-2 for v in states)
    assert positive+negative==len(states)==1<<18
    print('stable masks out of',len(states),'positive',positive,'negative',negative)


@cache
def tail_h(u,first=-1,last=-1):
    if not u: return int(first<0 and last<0)
    return sum(1 for order in permutations([i for i in range(4) if u>>i&1])
               if (first<0 or order[0]==first) and (last<0 or order[-1]==last)
               and all(TAIL[i]>>j&1 for i,j in zip(order,order[1:])))


@cache
def endblock(k,u):
    if k==0: return tail_h(u)
    a=TAIL_PORT
    if not u>>a&1: return h(k)*tail_h(u)
    returning=sum(tail_h(z,last=a)*tail_h(u^z) for z in range(16) if not z&~u and z>>a&1)
    return h(k)*tail_h(u)-end_high(k)*tail_h(u,first=a)+earlier(k)*returning


def target_lengths():
    ok=[]
    l=0
    while endblock(l,15)<=E+1:
        if l:
            w2=2*sum(colored(l-k)*sum(endblock(k,u)*tail_h(15^u) for u in range(16))
                     for k in range(1,l+1))
        else:
            w2=sum(tail_h(u)*tail_h(15^u) for u in range(16))
        if 2*w2-endblock(l,15)>=E-1: ok.append(l)
        l+=1
    assert ok==list(range(82,135))
    print('target envelope',ok[0],ok[-1])


if __name__=='__main__':
    target_lengths()
    cases=[u for l in range(19) for u in finite_cases(l)]
    print('all ordinary directed gain-two cases (length, mask, gain, first height):',cases)
    assert max(l for l,m,g,z in cases)==7
    stabilize()
