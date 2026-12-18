# Henriksson’s Selberg constants, an invisible local Euler parameter, and aliquot marks

Source: Adam Henriksson, [A counterexample to the generalized Riemann hypothesis for the full Selberg class, v1](https://hexagonmath.org/pdf/2612.03876v1). The paper reports a Lean-checked theorem and identifies the source declaration as SelbergZeros.Paper.degree25_counterexample; I read this version but did not rebuild Lean. Its conclusion concerns the **full Selberg class**, not Dirichlet GRH or automorphic GRH. The two branches use zeta to the 25th power if zeta already has a right-half-strip zero, or construct an entire degree-25 function using a correction at large primes. A local Euler factor can have all reciprocal roots of modulus one without forcing global zeros to lie on the critical line for this larger class.

## Equation ledger: actual roles versus cross-index identities

| Numbers | What drives the equation |
|---|---|
| 9, 16, 25 | N^9 chosen primes near N^16 generate 1−N^(9−16s), with real zero center 9/16. The Fourier dimension, Euler-factor degree and unmarked prime-power exponent are 25. The cutoff N^25 separates one marked prime from products of two (N^32>N^25). The identity 9+16=25 is real arithmetic and yields the tail exponent (25−16)/25=9/25, but squareness is not used in Rouché's argument. |
| 11/20, 23/40, 3, 1/80 | Rectangle ends and imaginary cap. The real ends differ by 1/40 and are 1/80 from 9/16; each changes 9−16s by ±1/5. Thus 11 is also a numerator of a real strip edge, independent of the Fourier polynomial exponent 11. |
| 16, 2π, 1, 3−e | The center spacing is 2π/(16 log N), the disk radius is 1/(16 log N), and the unit-circle lower bound for `1−exp(−w)` is 3−e. Here 3 is a Taylor-series estimate, not a chosen prime. |
| 4/5, 64/5, 3/5 | Prime-window exponent, the length N^(64/5) at scale N^16, and the Dirichlet absolute-convergence bound. Since 9−16·(3/5)=−3/5, the prescribed prime block has small weighted norm but the uncontinued series cannot be summed at 9/16. |
| 2, 11, 12, 15, 24, 25 | The radial density in dimension 25 contains (1−u²)^11 and sphere weight t^24. Endpoint vanishing of order 11 lets both the kernel and its first derivative decay with exponent 12. Against weight t^−15 the two radial integrals have powers 9 and 10, strictly below the respective integrability limits. |
| 2, 5, 10, 20, 30, 50; 5/2, 16/5, 4, 3 | Scaling r_n=n^(1/25)/N², radial weight and Mellin normalization give N^30, N^(50σ), and operator decay N^−5. The Mellin-tail estimates use N^(25−50σ)+N^(10−25σ), bounded by N^−5/2 on the rectangle; N^−16/5, N^−4, N^−3 are subordinate errors. The normalized proof constants regulate a norm, not a count of graph vertices. |
| 64/63, 1/63, 1/2; 2^−13, 1/25000, 63/500, 1/8, 21/1000, 1/3, 1/40, 1/10, 64/189 | Explicit Neumann and Banach margins in §§2–3, not thresholds of the method. For example, 64/63 comes from an operator bound 1/64; multiplying it by the nonlinear Lipschitz bound 1/3 gives 64/189. The 1/2 coefficient cap is separate from the norm estimate. |
| 3, 4, 2, 1; 31/20, 32/20, 16 | The zero-free edge uses 3+4 cos u+cos 2u=2(1+cos u)². In §6 the integrated-Perron line 11/20 gives error x^(31/20); squaring h=x^(4/5) gives x^(32/20). The tent weight then gives the weaker explicit prime lower bound h/(16 log x). This is a conditional derivation in one branch; the paper also cites an unconditional short-interval result. |

## A local root tournament cannot read the prime coefficient

For odd degree d=2m+1 and real −1<t<1 put
```text
P_t(X) = 1 − t X + t X^(d−1) − X^d.
```
This is the source's local polynomial when d=25. Its unit roots satisfy
```text
X^(d−1) (X−t)/(1−tX) = 1.
```
On the circle the derivative of the phase of the left side with respect to the angle is (d−1)+(1−t²)/|X−t|²>0. The total winding is d, so the roots are simple, including the fixed anchor 1. Orient each pair of roots by the forward open semicircle. There are no antipodes: common roots X and −X would require 1+t X^(d−1)=0, incompatible with |t|<1. Continuity in t therefore preserves every arc in circular order anchored at 1. At t=0 this is the carousel tournament on the regular d-gon. At d=25 every such tournament is the very same marked regular tournament of outdegree 12, with 650 cyclic triangles (=25·624/24).

Yet [X]1/P_t(X)=t, which is exactly the first prime coefficient; the first Newton sum of the reciprocal roots is also t. Thus neither the unmarked tournament nor the tournament with the fixed root and circular labels can recover the local first-prime coefficient. This is an exact information-loss comparison, not a transfer of the paper’s zeros to a Dirichlet L-function. The [Dirichlet-GRH tournament archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/research/dirichlet-grh-twin-displacement-exact-stage-separation.md) keeps arithmetic residue quotas from actual prime data; the arcs in this new local observer retain no such marks.

The strength of the lost geometry can be quantified. Put Q(X)=1+tX^(d−1). At its roots P_t(X)=X(1/t−t), and multiplying shows Res(Q,P_t)=(1−t²)^(d−1) (the t=0 identity follows by continuity). At each root of P_t, P_t(−X)=2Q(X). If r_i are the roots, their product is 1. Multiplying the pair-sums from P_t(−r_i) therefore gives
```text
prod_{i<j} |r_i+r_j| = (1−t²)^m.
```
The absolute product tends to zero while the tournament stays fixed. At 25, m=12, matching the analytic decay exponent numerically but for a separate algebraic reason.

## Aliquot, squares and {2,3,11}

At t=0, P_0=1−X^25 has distinct root orders 1,5,25, with proper-order sum 1+5=6=s(25), where s denotes the aliquot sum. At t=−1, P_−1=(1+X)(1−X^24): the allowed orders are divisors of 24=2³·3, with order 2 marked twice at the root −1. The proper-order sum is s(24)=36=6²; the complete divisor sum is 60 and becomes 62 if the repeated factor of order 2 is charged. These are exact evaluations on the divisor sets of the source’s two local polynomials, not reasons the analytic constants were chosen. The [signed aliquot archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/twin_aliquot_signed_contacts_chair44_20261208.md) similarly retains divisor-factor marks before interpreting square numerology. Also s(11²)=12, matching the next integer after the exponent 11 in the spherical kernel; here there is no theorem relating the two procedures.

A different, finite mark using 11 retains some of what the complex-root carousel discards. Over F_11 and only on nonzero inputs, x^24=x^4 and x^25=x^5. Apart from the fixed root 1 the distinct roots are:
```text
t mod 11       non-anchor roots
0              3,4,5,9
3              2,6
6              7,8
10             10
all others     none
```
This uses the exact factorization (1−x)[1+x+x²+x³+x⁴−t x(1+x+x²)] on the unit set. In the Paley(11) convention a→b when b−a is a square, t=0 gives the regular tournament on the five nonzero squares (multiplication by a square acts transitively); t=3 and t=6 give transitive triples when the anchor is included. Thus even this separate finite observer distinguishes some marked residue classes, but is not injective. The [archive’s level-11 dyadic register](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md) is a different named readout; the shared number 11 is a cross-index unless one supplies a map. No complex-root argument is being reduced modulo 11.

```js
const mod=x=>(x%11+11)%11;
const expect=["3459","","","26","","","78","","","","10"];
for(let t=0;t<11;t++){
 let a=[];
 for(let x=2;x<11;x++)if(!mod(1-t*x+t*x**4-x**5))a.push(x);
 if(a.join("")!==expect[t])throw Error([t,a]);
}
```
