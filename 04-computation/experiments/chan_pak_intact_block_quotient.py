"""Independent controls for the two-visits bound and the fixed 5,32 controller."""
from functools import lru_cache
from itertools import product, combinations
from chan_pak_independent_questions import apex, covers, slots, relays, word_value, check


def out(n,a):
    b = [0]*n
    for i,(x,y) in enumerate(combinations(range(n),2)):
        if a>>i&1:
            x,y = y,x
        b[x] |= 1<<y
    return tuple(b)


def strong(B):
    for i in range(len(B)):
        mask = 1<<i
        for _ in B:
            for v,row in enumerate(B):
                if mask>>v&1:
                    mask |= row
        if mask+1!=1<<len(B):
            return False
    return True


def all_visits(B):
    """Base 3 counts avoid enumerating orders of the duplicate copies."""
    n = len(B)
    steps = [3**i for i in range(n)]
    @lru_cache(None)
    def ok(mask,last):
        if not mask:
            return True
        return any(mask//step%3 and (last==n or B[last]>>j&1)
                   and ok(mask-step,j) for j,step in enumerate(steps))
    full = sum(steps)
    return all(ok(full+sum(t for i,t in enumerate(steps) if a>>i&1),n)
               for a in range(1<<n))


def checks():
    for n in range(3,6):
        num = 0
        for a in range(1<<(n*(n-1)//2)):
            B = out(n,a)
            if strong(B):
                check(all_visits(B),B)
                num += 1
        print(n,num,'strong labelled quotients, all subsets')
    check(not all_visits(out(3,0)),'nonstrong control')
    A = apex((1,0,0))
    F = covers(A)
    check((F[1],slots(F,2))==(5,32),F)
    for n in range(1,5):
        for w in product((0,1),repeat=n):
            V = apex(w)
            f = covers(V)
            T = relays(A,V)
            H = covers(T)[1]
            check(H==27*slots(f,2)-17*f[1],(w,H))
            check(H==2*5*f[1]+(32-5)*(slots(f,2)-f[1]),w)
    print('30 direct cyclic enclosures')
    # Fixed-length arithmetic control. All 2^14 interior words are tested.
    for p in (23,61,101):
        results = []
        for t in (1,7):
            hits = good = exact = 0
            N = t*p
            for middle in product((0,1),repeat=14):
                w = (1,)+middle+(0,)
                h,k = (word_value(w,z,1<<64) for z in (1,2))
                H = 27*k-17*h
                if (H-N)%(3*N):
                    continue
                hits += 1
                good += all(any(word_value(w,i,q) for i in range(1,(q+1)//2))
                            for q in (3,5,7,11,13,17) if h%q==0)
                exact += H==N
                check((H//N-1)%6==0,(H,N))
            check(0<good<=hits and not exact,(p,t,hits,good))
            results.append((hits,good,exact))
        print('prime, (hits, G=1, exact) for p and 7p',p,results)


if __name__=='__main__':
    checks()
