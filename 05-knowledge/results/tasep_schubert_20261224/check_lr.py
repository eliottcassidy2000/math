"""Four direct constant-term tests of the embedding in TWO.md (3)."""
from two import decode, lift, flags, code, check
from check_two import signed

def lr(r,D,L,M,Q,want):
    a = r+D
    h = a+2*r
    n = h+2*a
    H = ((a,)*r + (h,)*a + tuple(range(h+1,h+r+1))
         + tuple(range(h+r+D+1,h+2*r+D+1)))
    A = decode([r-1-i+D-Q[r-1-i] for i in range(r)],a)
    B = (tuple(range(1,r+1)) + tuple(r+i for i in decode(L[::-1],a))
         + tuple(r+a+i for i in decode(M[::-1],a)))
    sig = lift(n,H,A,B)
    check(sig is not None)
    lam,p = flags(H)
    C = decode([n-i+l for i,l in enumerate(lam,1)],n+r)
    rho = tuple(sig[i-1] for i in C)
    f = [v-i for i,v in enumerate(p,1)]
    check(sum(code(C))-sum(code(sig)) == sum(code(rho)) == sum(f))
    out = signed(rho,(0,)+lam,f)
    print("n",n,"LR",L,M,Q,"term",out,"code",code(sig),flush=True)
    check(out == ({sum(Q): want} if want else {}))


if __name__ == "__main__":
    lr(2,2,(1,0),(1,0),(2,0),1)
    lr(2,2,(1,0),(1,0),(1,1),1)
    lr(2,2,(2,0),(1,1),(2,2),0)
    lr(3,3,(2,1,0),(2,1,0),(3,2,1),2)
