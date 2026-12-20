# Odd Pollock corrections: the exact common-axis spectrum and the smallest unit witness

[Hadamard's even spectrum](https://github.com/eliottcassidy2000/math/blob/40470bfa6e934a54a739118b31ac0e960044b7b4/research/hadamard-pollock-four-slot-even-spectrum-and-parity-law.md) leaves an odd parity exchange, and [Euler's common-axis argument](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md) excludes odd primes from it. The full common-axis spectrum is **all positive odd composite numbers except prime squares**. In the unrestricted odd exchange, even correction **1** is possible; the smallest cap on the positive indices is **271**.

## Coordinates and the spectrum

For an odd correction, one tuple is all even and the other all odd. They have common sum 2C with C odd (square sums agree mod 8, so the even tuple has an odd number of entries congruent to 2 mod 4). In each tuple the doubled Walsh axes w=(x,y,z) are odd, and the entries are
```
(C+x+y+z)/2, (C+x−y−z)/2, (C−x+y−z)/2, (C−x−y+z)/2.
```
Distinctness is exactly pairwise distinct absolute axes. The square sum is C²+|w|², and the signed tetrahedral difference is half the difference of signed axis products. Conversely, common norm and odd half-product difference give a valid parity exchange at any sufficiently large common odd C: the product determines the sum of the three signed axes mod 4, so the two homogeneous index parities differ.

Suppose a common absolute axis w>0 remains. Arrange this axis positive on both sides by simultaneously reversing two signs inside each triple if necessary, which preserves its product. Write the other signed axes as a,b and a',b'. Then w divides the correction m, and n=m/w=|ab−a'b'|/2. With s=(a+b)/2, t=(a−b)/2 and likewise s',t', equality of the two-axis norms gives
```
n = |s²−s'²| = |t²−t'²|.
```
A zero among these four coordinates would mean a repeated absolute Walsh axis within one tuple, hence is forbidden.

- If n=1 there is no admissible positive difference-of-squares pair: the only absolute pair is (1,0).
- If n=p is prime, its only absolute pair is ((p+1)/2,(p−1)/2), from factors 1 and p. The two equations must use complementary orders (their signed differences cancel). This forces {|a|,|b|}={1,p} on both sides.
- If n=p², the second possible pair from factors p,p is (p,0), which is forbidden. The remaining pair forces {|a|,|b|}={1,p²} by the same argument.

The allowed common divisors w when m is 1, p, or p² now exhaust the cases: either n=1, or the shared w repeats one of 1,n. Conversely all other positive odd m have a factor pair m=uv with 1<u<v. The odd Walsh triples (1,u,v) and (−1,u,v) have the same norm and product difference 2m; no axes repeat. This proves the exact spectrum, and by the polynomial identity O(n)=4T(n)−2n²−n it multiplies by four for octahedral corrections.

## A sharp cap for one unit

Take equal-norm Walsh triples (53,89,181) and (65,71,185), whose products are 853777 and 853775. At C=219 the matching tuples are (1,37,129,271) and (14,20,134,270), with first and second sums (438,91452), and tetrahedral totals 3729181 and 3729180. This also gives an octahedral correction of four.

Here is the full finite certificate for minimal cap and radius, not a cap on the allowed search for an arbitrary odd correction. For sorted absolute odd axes x<y<z, let S=x+y+z. With positive product, the offset numerators from the center have extremes −(S−2x),S; a negative product reflects this interval. Unit difference requires both products to have the same sign (opposite signs have magnitude sum at least 30). The common span for a pair of triples is therefore [max(S,S')+max(S−2x,S'−2x')]/2. Each individual span is y+z. In particular searching to cap 271 requires only y+z≤270. The following exhaustive arithmetic replay has exactly one qualifying pair, with span 270; an independent search on Q≤43491 gives the very same pair.
```python
from collections import defaultdict

def replay(cap_search):
    by_sphere = defaultdict(dict)
    n = 0
    for x in range(1, 271, 2):
        for y in range(x+2, 271, 2):
            for z in range(y+2, 271, 2):
                q = x*x + y*y + z*z
                if (y+z > 270 if cap_search else q > 43491):
                    break
                n += 1
                s = x+y+z
                by_sphere[q].setdefault(x*y*z, []).append((x,y,z,s))
    out = []
    for q, tab in by_sphere.items():
        for p, rows in tab.items():
            for a in rows:
                for b in tab.get(p+2, []):
                    span = (max(a[3],b[3]) +
                            max(a[3]-2*a[0],b[3]-2*b[0]))//2
                    if not cap_search or span <= 270:
                        out.append((q,a,b,span))
    assert n == (100232 if cap_search else 95952)
    assert out == [(43491,(65,71,185,321),(53,89,181,323),270)]

replay(True)
replay(False)
```
Consequently a unit needs all three absolute axes to move. This is one sharp four-slot exchange, not a representation of an arbitrary target by four, five, or seven terms.
