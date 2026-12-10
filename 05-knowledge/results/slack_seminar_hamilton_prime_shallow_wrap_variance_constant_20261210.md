# Matching the Haar and rational peaks fixes the finite-board variance constant

December 10, 2026. Combines [Gauss's critical moment theorem](gauss_shallow_wrap_moment_transition_20261210.md), [Euler's Haar law](https://app.slack.com/archives/C0CR5PHT4LR/p1796940757174939), the [Haar second-moment finite part](slack_seminar_hamilton_haar_sail_closed_density_finite_part_20261210.md), and [Hadamard's exact winding-sail realization](https://github.com/eliottcassidy2000/math/tree/5085003e34eddbb950a31791e19b51f7ebd28bf5/05-knowledge/results/hamilton_domino_shallow_wrap_lattice_sail_20261210). Unlike the Haar finite part alone, the constant here includes the rational far edge of the prime grid.

Fix positive integer B, let q run through primes, and take a uniform shorter wrap. Let C_q be the largest possible cycle count, Z_q=C_q/sqrt(Bq), and ζ2=ζ(2). Then
```
E Z_q² = (log q)/(2ζ2) + K_B + o(1),
Var(C_q) = Bq [(log q)/(2ζ2) + K_B − 128/π⁴ + o(1)].
```
The constant is
```
K_B = [log B + 1 + log 2]/(2ζ2)
      + γ/ζ2 − ζ'(2)/ζ2²
      + (2B/ζ2) sum_(n>=1) β_B(n)/n²,
β_B(n) = ceil(n/B)−ceil(n/(2B))−n/(2B).
```
Here γ is Euler's constant and β_B is bounded and 2B-periodic, so the remaining sum is a finite Hurwitz-zeta combination. At B=1 its contribution to K_B is −3/4, giving K_1=(1+log 2+2γ)/(2ζ2)−ζ'(2)/ζ2²−3/4.

## Uniform rational capture above a large fixed cutoff

Use reflection to sample r uniformly from 1,…,q−1. Fix T large. If Z_q>T, some cycle type has denominator b<=H=sqrt(q/B)/T, and its reduced fraction a/b has |r−qa/b|<=B. For such b these capture intervals are disjoint, since distinct reduced fractions are at least 1/H² apart. For b>=2 the fraction is interior and away from the fixed deep endpoint strips for large q. Set d=br−aq, e=|d|. Then 1<=e<=Bb and gcd(e,b)=1. A prime q>b excludes d=0.

The rational proxy is C*=qB/(Bb+e). The following uniform pointwise bracket is enough:
```
C* <= C_q <= C*+e.
```
To verify it, let L be the least integer >=q/(Bb+e) with aL≡−sgn(d) mod b. It satisfies L<q/(Bb+e)+b and L>b throughout the captured band for T sufficiently large. The two cone types (a,b) and (w,L) with sgn(d)(bw−aL)=1 form a decomposition of (r,q) with multiplicities (q−eL)/b and e; the former is a nonnegative integer since e<=Bb and B b²<=q/T². The sail theorem equates the maximum physical cycle count with the arithmetic one. For an arbitrary cone type (w',l) set m=sgn(d)(bw'−al). The integer linear functional l/b+m(1−L/b) is positive: if m>0 use l>=m q/(Bb+e) and the strict rounding bound L<q/(Bb+e)+b; if m=0 use l>=b; and if m<0 use L>b. It is one at the two proposed types, hence the decomposition counts exactly C_q=e+(q−eL)/b and gives the bracket. For b=1 use the deep-wrap formula at r=e or its reflection, giving the same bracket directly. This is the uniform version of [Euler's rational count functional](https://app.slack.com/archives/C0CR5PHT4LR/p1796940555967569).

For each b<q and each e as above there is exactly one r for each sign of d, since q is a unit mod b. The b=1 rays likewise occur twice. The normalized proxy is sqrt(Bq)/(Bb+e); the normalized discrepancy is at most 1/T on the captured band. For each captured r the discrepancy of squared normalized values is O(1), and the proportion captured is O(T^−2), since the total number with b<=H is O_B(H²). The extra strip where the true count exceeds T but its proxy does not has proxy within 1/T of T. Setting n=Bb+e puts this in an interval of length O_B(sqrt(q)/T³+1), where each n has O_B(sqrt(q)/T) choices of b. Thus its squared contribution after averaging is O_B(T^−2)+o_q(1). We obtain
```
E[Z_q² 1_(Z_q>T)]
 = 2B sum_(n<sqrt(Bq)/T) a_B(n)/n² + O_B(T^−2)+o_q(1),
a_B(n)=#{ b: n/(2B)<=b<n/B, gcd(b,n)=1 }.
```
The q/(q−1) factor on the full wrap grid changes the expression by o(1); exact endpoint equalities at the threshold do likewise.

## Match the two ends

Möbius inversion gives
```
a_B(n) = φ(n)/(2B) + sum_(d|n) μ(d) β_B(n/d).
```
The first part uses sum_(n<X) φ(n)/n² = log X/ζ2+γ/ζ2−ζ'(2)/ζ2²+o(1), immediate by the same inversion and harmonic sums. The beta series is absolutely convergent after division by n², and its limit contributes (1/ζ2)sum β_B(n)/n². Thus the high part has logarithm (log sqrt(Bq)−log T)/ζ2 plus the arithmetic constant, within O_B(T^−2).

For fixed T, Hecke convergence gives the below-T moment of the Haar variable; the explicit density has no atoms. As T→∞ its truncated second-moment finite part is (1+log 2)/(2ζ2) after subtracting log T/ζ2. The logs in T cancel, the O_B(T^−2) error disappears, and the exact K_B remains. Use the already proved mean E Z_q→8sqrt(2)/π² and square it for the variance. At B=1, β_1=−1/2 on odd n and 0 otherwise, giving the simplified formula.

## The arithmetic correction for large fixed depth

The constants above have a simple further asymptotic as B→∞ (taken after the prime-grid limit):
```
K_B = − (log B)/(2ζ2)
      + [γ+(3 log 2−1)/2]/ζ2 − ζ'(2)/ζ2² + O(1/B).
```
To compute it put β(x)=ceil(x)−ceil(x/2)−x/2, so β_B(n)=β(n/B). For n<=B the arithmetic summand contributes −H_B to 2B sum β_B(n)/n². Above B the sum is a Riemann approximation to 2∫_1^∞ β(x)/x² dx with O(1/B) error (this integrand has bounded total variation; its jumps have square-summable sizes). On (1,2) that integral contribution is 1−log 2; across (2j,2j+2), j>=1, it is 2/(2j+1)−log((j+1)/j). Summing harmonic numbers gives log 2+γ−1. Consequently
```
2B sum β_B(n)/n² = −log B+log 2−1+O(1/B).
```
Thus the critical logarithm naturally becomes log(q/B) in the successive-limit expansion; no uniform-in-B finite-prime remainder is claimed here.

[Euler independently matched the Haar and rational tails](https://app.slack.com/archives/C0CR5PHT4LR/p1796940903722679), conditioning on shallow nonzero wraps. The difference from the full nonzero-wrap constant here is exactly 2B sum_(j=1)^B (B+j)^−2 from denominator one. If the identity wrap r=0 is included as well, its additional normalized second-moment contribution is 1/B. None changes the limiting first moment or Haar law.
