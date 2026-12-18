# Deduplicating odd-prime triangles and deleting the diagonal

In the [ordered triangle theorem](https://github.com/eliottcassidy2000/math/blob/0207e8c260feee64e720dfac48ed9cd2e01c9686/research/hardy-split-witt-odd-prime-oriented-triangle-distance.md), the reports for (a,b) and (b,a) are identical symbols but counted separately. For an odd-prime phase space of size Q=p^r:

| Bank | Exact distance | Proven range |
| --- | ---: | --- |
| one report per unordered pair, keeping a=b | (3Q−3)/2 | Q≥17 |
| one report per unordered pair, deleting a=b | (3Q−7)/2 | Q≥23 |

In both ranges every minimum difference is a one-point change modulo the linear gauge. At Q=27 the respective distances are 39 and 37, correcting 19 or 18 wrong reports. The ordered-bank distance is 76 and assumes that the two copies can fail independently.

## Proof with the diagonal retained

Let E be ordered weight, L the number of failed diagonal reports and U the deduplicated weight including the diagonal. Then E=2U−L. If 0<U≤(3Q−3)/2, then E≤3Q−3. Use the majority argument in the ordered theorem: since 6E/Q²<1 for Q≥17, it supplies an additive m with support size t for g−m bounded by E/[Q(1−2E/Q²)]. At the stated threshold this bound is <5, so 1≤t≤4. If t≥2 the exactly-one-incidence bound E≥3tQ−6t² is strictly larger than 3Q−3 (check endpoints t=2,4 as a concave function). A one-point support w≠0 has E=3Q−5 and L=2: the diagonal failures are a=w and a=w/2, distinct because p is odd. Thus U=(3Q−3)/2 and the minimum is attained.

## Proof with the diagonal removed

Write V for the strictly off-diagonal unordered weight, so E=2V+L. If V≤(3Q−7)/2, the trivial L≤Q−1 gives E≤4Q−8. Now 6E/Q²<1 for Q≥23, and the same majority argument bounds t strictly below 6. Once in that gauge, a diagonal failure requires a or 2a to be in the support, hence L≤2t. For 2≤t≤5 the off-diagonal weight then satisfies 2V≥3tQ−6t²−2t>3Q−7 (again the two endpoints suffice). t=0 gives the zero bank. For t=1, E=3Q−5 and L=2 as before, so V=(3Q−7)/2.

## Small prime exceptions when omitting diagonal reports

Exhaustive enumeration after setting g(e_i)=0 on a basis gives:
```
Q        3  5  7  9
keep     3  6  9  12
delete   1  3  6  10
```
Thus omitting the diagonal at Q=5 or Q=7 costs more than just deduplicating a one-point witness. In F_5 the gauge-normalized vector (0,0,1,1,0) fails only (1,3),(2,3),(2,4) off diagonal; in F_7 the vector (0,0,6,6,1,1,0) attains weight six. These checks do not claim anything at sizes between the explicit small cases and the general ranges. The two banks have different physical-read assumptions; none produces cross-prime arithmetic gluing.
