# Binary cover weights close the remaining million-screen wheel ratios

**FINITE-EXACT** for synthetic width-eight full-mask wheels, minimizing over all allowed common-prefix ratios. The [all-ratio million screen](https://github.com/eliottcassidy2000/math/blob/6710babd4207f5b588103257adf87aff0d89954e/research/gilbreath-all-ratio-eighth-power-wheel-minima-million-screen.md) leaves three ratios. The exact binary decoding here closes them. In both prime wheels the number of branches is exactly (p−1)/8−1: **93,661 at 749,297; 97,786 at 782,297**. The upper bounds are the pinned screen's disjoint-tiling constructions. These are not realizations by consecutive primes.

## Binary certificate and faster quotient

An (m−2)-arm cover, m=(p−1)/8, would have exactly enough hits to pack the complement of the 16 nonzero stem residues, so the log step mask B must solve FB=Y modulo H=X^(p−1)+1 in F2 with weight exactly m−2. Here F is the eight-log stencil and Y is the all-ones indicator minus the stem. This needs an actual minimum-weight representative, not just a character test. Use the [Pascal-fold decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/ea31504df019a9999f9414d8d07b65e14605850a/concepts/guarded-computation/gilbreath-skipped-dyadic-wheel-exact-minima-and-pascal-decoder.md) and the earlier [binary wheel-rank calculation](https://github.com/eliottcassidy2000/math/blob/7f0848feab8b1b2c9a92fafc86517174d1282395/research/gilbreath-full-continuation-binary-rank-fermat-lanes.md).

If sF≡D mod H, D=gcd(F,H), form Z=sY mod H by just 16 cyclic shifts of s and optionally the all-ones vector (multiplying by the latter reads the parity of s). Divide Z by D over F2 to get B and verify FB=Y by eight more cyclic shifts. This avoids a dense polynomial product. Both gcds are (X+1)^7. Hence all homogeneous corrections are period-eight vectors with even period weight: multiply their period by 1+X^8+X^16+... and use H/D=(1+X)(1+X^8+...). The eight class counts of B therefore give the exact minimum by testing just 128 even sets of class complements. Equivalently, choose the cheaper class setting independently and, if that flips an odd number of classes, pay the cheapest switch back. Independent binary arithmetic in Python and JavaScript gives the same weights.

| p | Normalized prefix ratio | Required weight | Minimum binary weight |
|---:|---:|---:|---:|
| 749,297 | 393,173 | 93,660 | 373,832 |
| 782,297 | 427,542 | 97,785 | 390,111 |
| 782,297 | 617,574 | 97,785 | 390,289 |

Together with the pinned screens, this leaves no candidate at the counting bound in the eighth-power transversal scan below one million. Larger primes and arbitrary nontransversal tiles are outside this claim.

## Replay (Python)

```python
from sys import argv
def logs(p):
    n=p-1
    for g in range(2,p):
        L=[-1]*p
        x=1
        for i in range(n):
            if L[x]>=0: break
            L[x]=i
            x=x*g%p
        else: return g,L
def div(a,b):
    z=0
    j=b.bit_length()
    while a.bit_length()>=j:
        k=a.bit_length()-j
        z ^= 1<<k
        a ^= b<<k
    return z,a
def fold(a,b,e):
    if not e:return sum(map(min,a,b))
    h=len(a)//2
    t=zip(a[:h],a[h:],b[:h],b[h:])
    if e>=h:
        x,y=zip(*[(a+c,b+d) for a,c,b,d in t])
        return fold(x,y,e-h)
    x,y=zip(*[(min(a+c,b+d),min(a+d,b+c)) for a,c,b,d in t])
    return fold(x,y,e)
def solve(p,ratios):
    g,L=logs(p)
    n=p-1
    H=(1<<n)|1
    U=(1<<n)-1
    F=sum(1<<L[a] for a in range(1,9))
    a,b,s,t=H,F,0,1
    steps=0
    while b:
        q=a.bit_length()-b.bit_length()
        if q<0:
            a,b,s,t=b,a,t,s
        else:
            a ^= b<<q
            s ^= t<<q
            steps+=1
    D=a
    k=a.bit_length()-1
    pure=1
    for _ in range(k):pure^=pure<<1
    print(p,g,k,D==pure,steps,flush=True)
    if D!=pure:return
    assert s.bit_length()<=n
    def rot(z,j):return ((z<<j)&U)^(z>>(n-j))
    v=0
    for j in range(1,9):v^=rot(s,L[j])
    assert v==D
    T=1<<(k-1).bit_length()
    for c in ratios:
        stem=[0]
        for i in range(16):stem.append((stem[-1]+c+(1-i%2 if i<8 else 5))%p)
        j=[L[(x-stem[-1])%p] for x in stem[:-1]]
        assert len(set(j))==16 and min(j)>=0
        Y=U; Z=U if s.bit_count()%2 else 0
        for h in j:
            Y^=1<<h
            Z^=rot(s,h)
        _,r=div(Y,D)
        if r:
            print(c,'no XOR',r,flush=True)
            continue
        B,r=div(Z,D)
        assert r==0
        z=0
        for a in range(1,9):z^=rot(B,L[a])
        assert z==Y
        w=[0]*T
        for i,x in enumerate(B.to_bytes((n+7)//8,'little')):
            for j in range(8):w[(8*i+j)%T]+=x>>j&1
        print(c,fold(w,[n//T-a for a in w],T-k),w,flush=True)
if __name__=='__main__':
    if len(argv)>1:solve(int(argv[1]),list(map(int,argv[2:])))
    else:
        solve(749297,[393173])
        solve(782297,[427542,617574])
```
