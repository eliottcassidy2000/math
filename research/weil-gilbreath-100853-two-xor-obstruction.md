# Three parity reports really are needed at the 100,853 reserve checkpoint

**Exact finite certificate on actual prime residues.** [Littlewood](https://github.com/eliottcassidy2000/math/blob/3ede377434bc14b61c70b8fced14f309dfa0200b/research/littlewood-gilbreath-deficient-seed-affine-hull-one-xor-obstruction.md) excluded one arbitrary XOR; two were open. At this checkpoint, **two arbitrary combined parity reports, even adaptive, cannot force the required reserve 39** in the compatible binary-seed model. [Fermat's three individual marks](https://github.com/eliottcassidy2000/math/blob/02edcb6ae20fb4a1cb3d903a0ee2c3ed97aad66f/research/gilbreath-deficient-reserve-three-mark-prime-certificate.md) therefore attain the exact clean-read optimum. This does not say that the corresponding integer wall is bad, nor does it establish any uniform guarantee.

## Certificate

Translate the actual seed to zero and use its first 71 coordinates as the free coordinates. The compatible *difference* between any other binary continuation and the actual continuation is the homogeneous backward Pascal inverse with those 71 initial bits, of length 162. These are free coordinates because the backward difference has leading coefficient one. Write V(x) for the 2,557 evaluations of the constant monomial, the 71 linear monomials, and all squarefree degree-two monomials, in that order.

The [319 witness seeds](https://github.com/eliottcassidy2000/math/blob/46cabfa89332cfd7f42e7f2c24567d2ccb090135/research/weil-gilbreath-100853-two-xor-witness.txt) are all distinct. After adding their inverses to the actual mark vector, their reserves are:

    reserve      33  34  35  36  37  38
    witnesses   16  71 101  85  37   9

The bitwise XOR of their V(x) is exactly V(0): an odd count of witnesses, even count of each marked coordinate, even count of every marked pair. Consequently every binary polynomial f of degree at most two satisfies

    f(0) = XOR over witness seeds x of f(x).

If two parity queries certified the actual transcript, on that transcript they would have fixed linear parts l₁,l₂ after translation, and each deficient seed must give a different answer to at least one. The product (1+l₁)(1+l₂) has degree at most two, equals one at 0, and vanishes on every deficient seed. Contradiction. This proof handles adaptation because the second query along the actual transcript is fixed once the first actual answer is specified. It also rules out a single binary report computed by any degree-two polynomial, not just linear XOR. Three raw reads suffice by the earlier construction.

## How the witnesses were found

Use the earlier [Pascal cost fold](https://github.com/eliottcassidy2000/abstract-structures/blob/21d1744c51cf03752dc72097ac38f5148d25dbb9/abstract-concepts/gilbreath-binary-aftershock-cap-one-pascal-decoder.md), retaining all cost levels below 39. At each level retain actual representatives for the affine span of evaluations of degree one and degree two. For alternative branches, take the union and row-reduce. For a product A×B on disjoint coordinates, choose anchors a₀,b₀; include all degree-two representatives of A with b₀, and of B with a₀. Also include all pairs of nonanchor degree-one representatives. The extra second differences generate every mixed monomial: the evaluations on (a,b), (a,b₀), (a₀,b), (a₀,b₀) XOR to the outer product (a+a₀)(b+b₀)^T in the mixed block and zero elsewhere. This proves the span recurrence exactly. Projection to the first 71 coordinates is allowed at any stage. The final row reduction expressing V(0) in terms of witness rows uses 319 of them. There is no need to trust that construction: the short independent verifier below accepts precisely the necessary certificate conditions.

The [affine-hull test](https://github.com/eliottcassidy2000/math/blob/3ede377434bc14b61c70b8fced14f309dfa0200b/research/littlewood-gilbreath-deficient-seed-affine-hull-one-xor-obstruction.md) is the degree-one version. The [marked two-cost reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/13fc86c0224e4f6c921d27fbd26a3bba76d304ca/abstract-concepts/gilbreath-pascal-reserve-pair-law-all-horizons.md) explains why disjoint coordinate sets can be convolved without identifying their marks. The [affine marked Tutte trace](https://github.com/eliottcassidy2000/abstract-structures/blob/f9f24241b355e98b291c351cfa5f10b6c0651ee6/research/reflected-pascal-affine-marked-tutte-decoder.md) similarly retains a named target rather than only an ambient rank; here that target is V(0).

## Independent verification

Save the linked witness list and give its path as the argument to this Python script. The verifier sieves the primes, computes the actual parity strip by repeated XOR differences (not by the fold used to find the witnesses), extends each proposed homogeneous seed directly along the Pascal recurrence, checks its reserve, and checks all 2,557 evaluation coordinates. Each hexadecimal integer stores its coordinate i in binary bit i.

```python
from collections import Counter
from pathlib import Path
import sys

def primes(n):
    isprime = bytearray([1]) * n
    isprime[0:2] = b'\0\0'
    for p in range(2, int(n**.5)+1):
        if isprime[p]:
            isprime[p*p:n:p] = bytes((n-1-p*p)//p+1)
    return [i for i, f in enumerate(isprime) if f]

p = primes(101000)
def parity_row(prime):
    j = p.index(prime)
    row = [(p[i+1]-p[i])//2 % 2 for i in range(1, j)][::-1]
    row_bits = sum(v << i for i, v in enumerate(row))
    return [(row_bits >> i) & 1 for i in range(len(row))]
def reads(prime, start, width):
    bits = parity_row(prime)
    v = sum(x << i for i,x in enumerate(bits))
    out = 0
    for t in range(start+width):
        if t >= start:
            out |= (v & 1) << (t-start)
        v ^= v >> 1
    return out
k,L = 71,162
old = reads(99991,9428,L)
actual = reads(100853,9499,L)
lags = [i for i in range(1,k+1) if i & k == i]
part = 0
for i in range(k,L):
    b = (old >> i) & 1
    for h in lags:
        b ^= (part >> (i-h)) & 1
    part |= b << i
assert part.bit_count() > 0 and actual.bit_count() == 62
assert ((actual^part) >> 128) == ((actual^part) & ((1 << (L-128))-1))
def feature(x):
    b = 1 | (x << 1)
    for i in range(k):
        if (x>>i)&1:
            row = x>>(i+1)
            b |= row << (1+k+i*(2*k-i-1)//2)
    return b
words = [int(x,16) for x in Path(sys.argv[1]).read_text().split()]
assert len(words) == len(set(words)) == 319
moments = 0
hist = Counter()
for x in words:
    assert x.bit_length() <= k
    v = x
    for i in range(k, L):
        b = 0
        for h in lags:
            b ^= (v >> (i-h)) & 1
        v |= b << i
    score = (v ^ actual).bit_count()
    assert score < 39
    hist[score] += 1
    moments ^= feature(x)
assert moments == 1
print(len(words), sorted(hist.items()), 'quadratic-evaluation XOR =', moments)
```
