"""Read the existing --emit bank on stdin; regenerate it with tail_targets.py."""
import sys

def F(x):
    v=0
    while x:
        q=x//2
        if not x%2:
            v+=q+(q%2)
        x=q
    return v

def rev(x,n):
    return int(f"{x:0{n}b}"[::-1],2)

def odd(n):
    return n//(n&-n)

def verify(formulas):
    for c in (1,7):
        for u in (1,7):
            if c%u:
                continue
            for B,L,A,C in formulas:
                assert L>7 and A%2
                # For Y=a*2^r, a=u*2^j; compare leading odd part and offset.
                assert (odd(u*(L+A)),B-(6*A if u==7 else 0)) != (c,c)
                # For Y=a*2^r-1, compare the analogous two coefficients.
                assert (odd(u*L),B-L+C+(4*A if u==7 else 0)) != (c,c)

def periodic_checks():
    for k in range(2,11):
        D=1<<k
        for u in range(1,D-1):
            c=D-1-rev(u,k)
            extra=(u%2)*(u<D//2)
            assert (D-1)*(F(u)+extra)-c*u>0
            x=u
            for i in range(3):
                y=D*x+u
                assert F(y)==F(x)+c*x+F(u)+extra
                x=y

def literal_examples():
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]/"chanpak_absolute_entropy_27_31_33"
    sys.path.insert(0,str(root))
    from tail_targets import Kernel, profiles, signature, strong, switched, path_counts
    data=[
      (65537,7,(8,9,3,52,7,23),(8,9,11,48,7,23),(2,24,67,101,77,87,3),(23,24,10,2),8),
      (458759,105,(2,20,9,35,13,23),(2,20,9,35,45,7),(12,9,34,52,39,3),(29,31,11,2),8),
      (4294967297,216671,(8,9,3,52,7,23),(8,9,11,48,7,23),(4,129,138,163,15,87,159,49),(23,24,10,2),24),
      (30064771079,360747031,(4,9,10,49,7,23),(4,25,10,49,5,23),(0,1),(25,28,10,2),2),
    ]
    for N,y,up,dn,V,key,g in data:
        k=Kernel(up,dn,0,*key)
        s=signature(V,profiles(V)[-1]).transfer(k)
        assert s.height(y,F(y))==N and s.gap==g
        a,b=profiles(up)[0],profiles(dn)[0]
        assert a[:2]==b[:2]==key[:2] and (b[2],b[2]-a[2])==key[2:]
        assert sum((v^w).bit_count() for v,w in zip(up,dn))==2
        boards=list(switched(V,y,k))
        assert all(strong(w) for w in boards)
        if len(boards[0]) <= 16:
            assert [path_counts(w)[0][-1] for w in boards]==[N+g,N]
        print(f"{N+g} -> {N} (gap {g})")
    assert 641*6700417==4294967297
    assert all(65537%p for p in range(2,257))

def main():
    nk,ns=map(int,next(sys.stdin).split())
    ks=[tuple(map(int,next(sys.stdin).split())) for _ in range(nk)]
    zs=[tuple(map(int,next(sys.stdin).split())) for _ in range(ns)]
    forms=set()
    gaps=set()
    for a,b,e,g in ks:
        for H,R,t,h,Z,J,E,_ in zs:
            forms.add((a*H+b*R-e*t,a*J+b*Z,a*h,a*(h-E)))
            gaps.add(g*t)
    assert (nk,ns,len(gaps),len(forms))==(26,52570,309,1366600)
    verify(forms)
    periodic_checks()
    literal_examples()
    print("No Fermat or sevenfold affine ray, for all emitted profiles.")

if __name__=="__main__":
    main()
