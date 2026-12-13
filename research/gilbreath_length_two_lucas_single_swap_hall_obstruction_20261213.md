# Adaptive one-swap pairing fails for a length-two Lucas band

[Hadamard's length-one theorem](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) achieves the maximum bias-independent acceptance using a word-dependent single swap. Its analogue already fails at interval length two. This is a limitation on pairing, not a statement about the original AMM deadline or the primes.

Fix a Lucas band of width n=2^k+2 and length a=2. The only starts are 0 and n−2. Thus H is the XOR of the two end-pair products. An accepting one-swap involution is a matching between outputs 0 and 1 in a Johnson graph layer (a coordinate transposition must exchange one 0 and one 1). An arbitrary equal-weight pairing instead can match the entire smaller side. Under an unknown common coin bias, fairness requires equal accepted counts at each weight: the n+1 Bernstein polynomials p^w(1−p)^(n−w) are linearly independent. Thus deficits at any single layer cannot be repaid by over-accepting at other layers.

## Ten sites

At n=10 and weight w=6, exactly 110 words are hot:
2·(C(8,4)−C(6,2)). This leaves 100 cold words. The cold word with all six middle bits one and all four end bits zero has no opposite neighbor: one swap cannot fill an end pair. Thus at most 99 cold words can be paired with one swap; all 100 can be paired without that locality restriction. Direct matching below attains 99 with one swap, and 100 with at most two. The same replay proves no width below ten fails within the a=2 family (all weights, n≥2).

## Infinite family with positive fractional deficit

At weight w the hot fraction is

    2 (w)_2/(n)_2 − 2 (w)_4/(n)_4,

where (u)_j is a falling factorial. Choose w nearest to n/√2. For r=w/n, expand at fixed r bounded away from 0 and 1:

    (w)_j/(n)_j = r^j − C(j,2) r^(j−1)(1−r)/n + O(n^−2).

The leading hot fraction 2r²−2r⁴ has stationary maximum 1/2 at r₀=1/√2. The first correction there is 4r₀(1−r₀)/n>0, so the cold side is strictly smaller for all sufficiently large k. But all C(n−4,w) words with both end pairs entirely zero are isolated cold vertices. Relative to the whole layer their fraction tends to (1−r₀)^4>0. Every one of these isolated words costs two acceptances versus unrestricted pairing (itself and an opposite word). This is a positive fractional layer obstruction, not just a single exceptional word.

The same band can be read by the [marked-start sweep](https://github.com/eliottcassidy2000/math/commit/f5993c5bf44dd5b77cc3f66b7a9628df39ce9181). Here learning the output and finding an opposite output close enough are different problems: the first is an XOR of two short products, whereas the second has isolated vertices even on the smaller side.

```python
def pop(x):
    return x.bit_count()

def pairs(n,w,r):
    s=n-2
    I=[3<<j for j in range(s+1) if j&~s==0]
    A,B=[],[]
    for x in range(1<<n):
        if pop(x)==w:
            (A if sum(x&i==i for i in I)%2==0 else B).append(x)
    if len(A)>len(B): A,B=B,A
    M={}
    def augment(x,seen):
        for y in B:
            if y not in seen and pop(x^y)<=2*r:
                seen.add(y)
                if y not in M or augment(M[y],seen):
                    M[y]=x
                    return True
        return False
    return len(A),len(B),sum(augment(x,set()) for x in A)

assert pairs(10,6,1)==(100,110,99)
assert pairs(10,6,2)==(100,110,100)
for n in range(2,10):
    for w in range(n+1):
        a,b,m=pairs(n,w,1)
        assert a==m
```
