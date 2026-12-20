# Sharp common-scalar precision for every odd Frobenius degree

[Weil's odd-extension transport](https://github.com/eliottcassidy2000/math/blob/ff079a85c6127f6df9d3a9c37c05b25eeb79a3b3/research/weil-paley-mod32-offset-odd-descent-and-prime-power-audit.md) gives a uniform common scalar mod 128 on traces divisible by four. The exact precision depends on the extension degree. For an odd field size q, odd d>1, and s≥1, write P_d for the trace polynomial with P₀=2, P₁(a)=a, P_(d+2)=aP_(d+1)−qP_d. Then
```
P_d(2^s x) ≡ x P_d(2^s)  mod 2^M    for all integers x,
M = 3s − 2 + v₂(d²−1).
```
This is sharp as an identity on the full lattice of traces divisible by 2^s: x=2 already prevents any common scalar one bit higher. For s=2, degrees 3 and 5 give modulus 128, degrees 7 and 9 give 256, and degrees 15 and 17 give 512. The d=1 map is exactly linear. The result is an algebraic transport law, not a claim that every witness trace is realized by a particular field or that the face formula holds on new anchors.

## Exact defect, not just a bound

For x not in {0,±1}, the stronger formula is
```
v₂(P_d(2^s x) − x P_d(2^s))
  = 3s + v₂(d²−1) − 3 + v₂(x³−x).
```
For x=0 or ±1 the defect is zero identically. In particular, the four-divisible trace case has an exception-free degree law rather than only a uniform modulus.

Write d=2m+1. Elementary coefficient extraction from the recurrence gives the coefficient of a^(2j+1) as
```
c_j = (−q)^(m−j) * (d/(2j+1)) * binom(m+j,2j),   0≤j≤m.
```
For example, sum the recurrence in a formal variable z to get the generating function (2−az)/(1−az+qz²); equivalently the coefficient of a^(d−2r) is (−q)^r d/(d−r) times binom(d−r,r), giving the displayed form. Put v=v₂(m(m+1)). Then v₂(c₁)=v−1. For j≥2, the numerator of the binomial contains the factors m(m+1) and (m−1)(m+2); the latter always has an even factor. Thus
```
v₂(c_j) ≥ v+1−v₂((2j)!).
```
Furthermore x^(2j+1)−x is divisible by x³−x, by the geometric sum in x². Relative to the cubic defect, the jth contribution has at least
```
(2j−2)s + 2 − v₂((2j)!) ≥ 1
```
extra powers of two, since s≥1 and v₂((2j)!)≤2j−1. The cubic term is therefore the unique least-valuation term. Substituting v₂(d²−1)=v+2 proves the exact defect. Every x³−x is even and for x=2 its valuation is one. Finally, a common scalar mod 2^(M+1) must match P_d(2^s) at the first test input, so it would imply doubling at the next input, where the exact defect forbids it.

The argument extends the [odd-extension parity transport](https://github.com/eliottcassidy2000/math/blob/ff079a85c6127f6df9d3a9c37c05b25eeb79a3b3/research/weil-paley-mod32-offset-odd-descent-and-prime-power-audit.md) at the polynomial level: divisibility of the whole lattice defect is controlled by a single surviving cubic term.
