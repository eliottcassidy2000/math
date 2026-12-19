# One opposite pair forces full symmetry in a centered prime-cube packet

Put F(x)=(x³−x)/6. Let p≥5 be prime and suppose five integers x_i≥2 satisfy Σx_i=5p and ΣF(x_i)=p³. Within this *centered* chart the following conditions are equivalent:

1. One index equals p.
2. Some pair of distinct slots has x_i+x_j≡0 mod p.
3. The whole multiset is p, p−u, p+u, p−v, p+v, where u²+v²=(p²+5)/6.

Thus an unpairable norm does not rule out the centered chart; it forces every solution into the completely unpaired chart. It also says exactly what must be preserved when passing from the rhombic-dodecahedral FCC chart to the Pythagorean pairing plane: an actual antipodal pair, not a scalar norm or local congruence lift of the singleton.

## Proof

The sum of cubes is 6p³+5p. Every x_i lies strictly between 0 and 2p, since F(2p)>p³. Moreover, if a pair sums to s, convexity forces

    Σx_i³ ≥ s³/4 + (5p−s)³/9.

The right side decreases up to s=2p and increases thereafter. At p it is (1/4+64/9)p³ and at 3p it is (27/4+8/9)p³, both larger than 6p³+5p for p≥5. Therefore p<s<3p. Condition 2 implies s=2p, an actual opposite pair of deviations about p. The other three deviations a,b,c sum to zero, and their cubic sum equals 3abc. Reducing the whole deviation cubic sum modulo p gives zero, so p|abc. Since every deviation has absolute value less than p, one is zero and the others are opposite.

Conversely, if one deviation is zero, the four remaining deviations a,b,c,−a−b−c have cubic sum −3(a+b)(a+c)(b+c). Modulo p this forces a modular opposite pair, so the preceding argument applies. Substitution gives the two-square equation. Conversely every two-square representation gives valid positive indices because sqrt((p²+5)/6)≤p−2 for p≥5. Distinctness additionally requires u,v nonzero and |u|≠|v|.

## Integral results beyond the single fixed chart

- p=53: (38,42,47,66,72) works despite the unpairable norm (53²+5)/6=469=7·67. It is the first distinct fully unpaired centered prime packet: exact replay through 199 finds no earlier one. At p=43 the unpaired packet (26,36,47,47,59) has a repeated index.
- p=163: (100,136,162,200,217) works with a singleton only one unit off the center and unpairable norm 4429=43·103. This is not the sign prescribed by Shannon's uniform local repair at this prime, and p=163 is not in the four locally blocked classes.
- For every prime p≤2200 in the four locally blocked classes 2,11,16,25 mod 27 (71 primes), the unit shift d≡p mod 3, |d|=1, supplies **no exact centered representation**, even with repeated indices. This is a finite result, not a global obstruction. The same modulus can admit positive representatives without one at the exact height/target.

Exact two-slot completion supplies the replay. If x+y=s and F(x)+F(y)=R, then `3xy=s²−1−6R/s`. Check integrality, and read x,y back from the discriminant s²−4xy. With a fixed singleton, loop over the two least quartet indices and complete the remaining two. Without a fixed singleton, loop over the first three sorted indices. The pair sum bound and x_i<2p ensure no solutions are omitted.

```python
from math import isqrt
from itertools import combinations_with_replacement
def f(x): return (x**3-x)//6
def prime(p): return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def completions(p,t=None):
    S,N=5*p,p**3
    if t is not None:
        S,N=S-t,N-f(t)
    k=3 if t is None else 2
    for pre in combinations_with_replacement(range(2,2*p),k):
        s=S-sum(pre)
        if s<2*pre[-1] or s>=4*p: continue
        R=N-sum(map(f,pre))
        if R<2 or 6*R%s: continue
        q=s*s-1-6*R//s
        if q%3: continue
        D=s*s-4*(q//3)
        if D<0: continue
        z=isqrt(D)
        if z*z!=D or (s-z)%2: continue
        x,y=(s-z)//2,(s+z)//2
        if pre[-1]<=x<=y<2*p:
            yield tuple(sorted((*pre,x,y) if t is None else (*pre,x,y,t)))
bad=[p for p in range(5,2201) if p%27 in (2,11,16,25) and prime(p)]
assert len(bad)==71
assert all(next(completions(p,p+(1 if p%3==1 else -1)),None) is None for p in bad)
first=next((p,x) for p in range(5,54) if prime(p) for x in completions(p)
           if p not in x and len(set(x))==5)
assert first==(53,(38,42,47,66,72))
assert (100,136,162,200,217) in completions(163,162)
```

[Shannon's local unit motion](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) and the [fixed-center nonpaired composite Pell families](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) play different roles. This result gives the exact prime-root symmetry closure when the *total* remains 5p, without fixing any named singleton in advance. It neither proves Pollock nor rules out charts with a moving total.
