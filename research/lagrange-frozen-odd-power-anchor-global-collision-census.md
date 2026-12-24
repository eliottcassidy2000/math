# Global collision census for frozen odd-power slopes

**Scope:** complete for derivative slope classes of distinct positive odd powers at odd integer cylinder centers whose 3-free part exceeds one. **Evidence:** proof reduction plus exact replay of a published complete integral-point table, with two text-extraction modes; no independent review of this note. This does not classify meetings of the physical integer orbits.

## Statement

For an odd integer center a, write |a| = 3^h A with A positive and coprime to 3. If A > 1 and p < m are positive odd integers, the derivatives of Y^p and Y^m at a have ratio in 3^Z if and only if

    A = 5, p = 25, m = 27.

The A = 1 case is excluded from this theorem. In that case class equality is governed by the 3-free parts of the exponents. When Taylor-linearized charts can be followed to their late windows, the derivative ratio modulo powers of 3 is unchanged by the initial odd steps; matching slope classes are not a proof that actual positive integer sites meet.

## Reduction and cutoff

The inherited arithmetic classification is in [the exact frozen-anchor classification](https://github.com/eliottcassidy2000/math/blob/6a0cb07cbb875252c8fbe94201e404d123fa1007/research/ramanujan-collatz-frozen-anchor-pair-classification-and-no-triples.md). Briefly, let d=m-p. The ratio (p/m) A^(-d) being a power of 3 is equivalent to p=g A^d, m=g 3^k, with an integer k>=1, e=3^k-A^d>0, e dividing d, and g=d/e odd. Here d is even. This follows by reducing p/m=A^d/3^k, whose numerator and denominator are relatively prime since 3 does not divide A. The recorded finite census through one million exponents and the [Nagell small-offset exclusion](https://github.com/eliottcassidy2000/math/blob/2891742dfed1ba447406a542a49cd5160feee341/research/ramanujan-collatz-anchor-nagell-uniform-gap-122.md) are not needed as completeness inputs.

Take Lambda=k ln 3-d ln A. We have 0<Lambda<=d/A^d. Use [Laurent, Corollary 2, Table 1 at m=10](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/133/4/82485/linear-forms-in-two-logarithms-and-interpolation-determinants-ii), with logarithmic heights ln A and ln 3, field degree one, and coefficient parameter b'=d/ln 3+k/ln A. For d>=2800, the upper bound for Lambda and A>=5 give b'<2d. The corollary then yields the necessary inequality

    d - ln(d)/ln(5) <= 25.2 ln(3) max(10, ln(2d)+0.38)^2.

It fails at d=2800. Thereafter the left derivative is >0.99, and the right derivative is <0.2: the nonzero derivative is 2*25.2*ln(3)*(ln(2d)+0.38)/d, a decreasing function in this range. Thus d<2800. This is uniform in A, unlike the [fixed-anchor Matveev cutoff](https://github.com/eliottcassidy2000/each-problem/commit/09d9a1f0a853debd53a50e0f08170821a90d9d4b).

Set u=A^(d/2) and write k=3j+s, 0<=s<3. Then X=3^(j+s), V=3^s u satisfy V^2=X^3-3^(2s)e. Every requested negative curve parameter has magnitude <=81*2798<226800. The complete [Bennett–Ghadermarzi integral-point calculation](https://doi.org/10.1112/S1461157015000182) covers all such curves. Use their [negative-parameter table](https://personal.math.ubc.ca/~bennett/0-10%5E6.pdf), not the positive-parameter table or the binary-cubic-form data. A missing curve in the table means there are no listed points; completeness comes from the cited source, not from checking equations in the download.

## Exact replay receipt

The PDF SHA-256 is 5ad1afe4b3f64fbebfc8939e297782392c0b04d544d51d2a50f97732b44ab903. Both `pdftotext -raw` and `pdftotext -layout` reproduced 117026 nonempty curve records and 296425 integral points. The parser checks distinctness, descending record keys, the count on every record, and all Mordell equations. The filter requests 3887 curve parameters (1029 nonempty), through 16983 (d,e,s) states; there are 42 intermediate (u,e,k) rows with u>1 odd and coprime to 3. The only full output is (A,p,m,d,e,k)=(5,25,27,2,2,3), checked directly by 5^2+2=3^3. Omitting the perfect-power filter would wrongly retain other intermediate rows. The hypotheses and derivative-ratio identity can be checked directly at the survivor; no inference to actual orbit coalescence is made.

Replay after downloading the named PDF and running `pdftotext -raw input.pdf table.txt`:

```python
import re
from collections import defaultdict

text = open("table.txt").read()
headers = list(re.finditer(r"^\s*(-\d+)[ \t]+(\d+)[ \t]+(?=\[)", text, re.M))
data, prev = {}, 0
for i, match in enumerate(headers):
    k, n = map(int, match.groups())
    end = headers[i+1].start() if i+1 < len(headers) else len(text)
    pairs = re.findall(r"\[\s*(-?\d+)\s*,\s*(-?\d+)\s*\]", text[match.end():end])
    points = [tuple(map(int, t)) for t in pairs]
    assert k < prev and len(points) == len(set(points)) == n
    assert all(y*y == x*x*x+k for x,y in points)
    data[k], prev = points, k
assert (len(data), sum(map(len, data.values())), min(data), max(data)) == (117026,296425,-999999,-1)

targets = defaultdict(list)
for d in range(2,2800,2):
    for e in range(1,d+1):
        if d%e == 0 and (d//e)%2:
            for s in range(3):
                targets[-3**(2*s)*e].append((d,e,s))
assert (len(targets),len(data.keys() & targets.keys()),sum(map(len,targets.values()))) == (3887,1029,16983)

def power_of_three(x):
    if x<1: return None
    k=0
    while x%3==0: x,k=x//3,k+1
    return k if x==1 else None

def exact_root(y,d):
    lo,hi=1,1<<((y.bit_length()+d-1)//d)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**d<=y: lo=mid
        else: hi=mid
    return lo if lo**d==y else None

intermediate, answer = set(), set()
for K, choices in targets.items():
    for X,V in data.get(K, ()):
        v=power_of_three(X)
        if v is None or V==0: continue
        for d,e,s in choices:
            if v<s or V%3**s: continue
            u,k=abs(V)//3**s,3*(v-s)+s
            if k<1 or u<=1 or u%2==0 or u%3==0: continue
            assert u*u+e==3**k
            intermediate.add((u,e,k))
            A=exact_root(u,d//2)
            if A is None or A<5: continue
            p,m=(d//e)*A**d,(d//e)*3**k
            assert m-p==d and p%2 and m%2
            answer.add((A,p,m,d,e,k))
assert len(intermediate)==42
assert answer=={(5,25,27,2,2,3)}
print(sorted(answer))
```

## Scope of transfer

The map sends a slope collision to a marked Mordell point, retaining the power-of-three coordinate, the exact power root, the divisor e, and the exponent gap d. Unmarked integral points do not give slope collisions. In particular, this packet does not decide which positive inputs ever coalesce, or any instance of Collatz convergence.