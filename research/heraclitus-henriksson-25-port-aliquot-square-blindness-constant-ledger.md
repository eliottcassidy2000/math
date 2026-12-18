# Henriksson's Selberg zero train: local rotation, aliquot sidecar, and equation constants

**Primary source:** Adam Henriksson, [A counterexample to the generalized Riemann hypothesis for the full Selberg class, v1](https://hexagonmath.org/pdf/2612.03876v1), especially §§2–3 and 5–7. [The reported Lean formalization](https://doi.org/10.5281/zenodo.25378276) is a separate cited deposit; this note does not rerun Lean or certify the whole theorem. The claimed scope is the **full Selberg class**. No conclusion about primitive Dirichlet GRH, Dedekind GRH, or automorphic GRH follows from this example.

## Three exact local transfers

### 1. The degree-25 local polynomial has a two-port real orthogonal realization

Write t for the marked prime coefficient and u=√(1−t²). On coordinates x₀,…,x₂₄ use the real matrix O_t given by
```
y₀=t x₀+u x₂₄,    y₁=u x₀−t x₂₄,    y_i=x_(i−1) for 2≤i≤24.
```
The two live ports form an orthogonal reflection and the remaining coordinates just shift, so O_t is orthogonal for −1≤t≤1. Expanding det(I−XO_t) by its directed cycle terms gives
```
(1−tX)(1+tX^24)−u²X^25 = 1−tX+tX^24−X^25,
```
the polynomial in §3. In particular the unit-circle condition is immediate *and does not record* t. At t=0 there is one delay loop of length 25; at t=−1 the ports uncouple into a one-coordinate sign and a cycle of length 24.

For the local logarithmic coefficients, b(p^k)=tr(O_t^k)/k because of the determinant identity. Up to k=23 the trace is t^k; at k=24 it is t^24−24t, and at k=25 it is t^25−25t²+25. These identities follow from the first terms of the formal logarithm, not from a distribution assumption. Rational Pythagorean pairs such as (3/5,4/5) or (5/13,12/13) make both ports rational. Six such parameter cases (including endpoints and zero) were checked at every power through 25 by integer matrix powers, below.

This supplies an exact input to the archive's [marked unweighted tournament cohort encoder](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/research/dirichlet_grh_unweighted_tournament_singular_quotients_20261212.md): for rational ports, encode each entry as a signed cyclic cross-shore average using an even common denominator. The marked quotient reconstructs the whole matrix (and thus t and its traces); forgetting the marks and keeping just the common norm 1 cannot distinguish even t=0 and t=−1. This is a **transfer of a finite encoding**, not a transfer of the archive's Dirichlet Jensen-polynomial equivalence to an arbitrary Fourier construction.

### 2. Proper-divisor bookkeeping detects the marked primes; squares miss all of them

Use the support formula for n<Y=N^25 from Proposition 5.2. Let P be the marked prime block (its primes exceed N^16), and let D(n)=∑_{d|n} a_N(d). There is at most one prime from P dividing n below Y, at exponent one (p²>N^32>Y). The count of divisors of n that are 25th powers is
```
B(n)=∏_{q|n}(1+floor(v_q(n)/25)).
```
If a marked p divides n, multiplication by p bijects these power divisors with the negative divisors p k^25. Therefore
```
D(n)=B(n)·1_{no marked prime divides n},    ∑_{d|n,d<n} a_N(d)=D(n)−a_N(n).
```
This is an exact **weighted** proper-divisor sidecar in the style of the archive's [aliquot carry comparison](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/collatz_two_carries_typology_20260927.md), not an identity for the ordinary aliquot map σ(n)−n.

Every square n<Y has **identically the unmarked divisor data**, since a square divisible by a marked p is at least p²>Y. The same holds for all perfect r-th powers with r≥2, while a_N(p)=−1 at every marked prime. At a square n=k² below Y, the coefficient is 1 exactly when k itself is a 25th power, since gcd(2,25)=1. Thus square readouts forget this whole prime sidecar rather than only losing its aggregate sign.

### 3. What puts the real center off the critical line?

The source marks N^9 primes near N^16, with negative coefficient. It obtains a local approximation proportional to 1−N^(9−16s), with central line 9/16, separation 2π/(16 log N), and comparison rectangle [11/20,23/40]×[−3,3]. At the vertical boundaries the exponent becomes +1/5 and −1/5, respectively. The Fourier correction, not the local orthogonality calculation, is what controls the error after enforcing the global functional equation; the comparison without that bound proves nothing about zeros.

## Equation constant ledger and independent echoes

| Numbers | Load-bearing role in the paper | Comparison with the archive |
|---|---|---|
| 2, 3, 4 | The pole-removing prime estimate uses 3+4 cos θ+cos(2θ)=2(1+cos θ)² in §6.1, an exact quadratic certificate; 2 also appears in the Gaussian radius scale N² and the functional-equation midpoint. | A square certificate is structural here; the isolated occurrence of 2 or 3 in an aliquot chain is not. |
| 11, 12, 24, 25 | In §2 the spherical marginal exponent is 11=(25−3)/2. It vanishes at the endpoints to order 11, and integrating by parts 12 times gives the decay power 12. The radial measure has power 24=25−1. | 11 in the [ternary Golay](https://github.com/eliottcassidy2000/numerology/tree/main/11) context is a code length, not a Fourier vanishing order. 24=2³·3 enters the delay genuinely; its appearance in a Mondrian partition is independent. 25=5² is a square, but the 25th powers in the coefficients are dictated by the Euler factors. |
| 5, 9, 10, 15, 16, 20, 23, 30, 40, 43, 50, 64, 69, 84 | The radius and sampling equations use r=n^(1/25)/N², weight r^(−15), prime interval exponent 4/5, correction terms in N^(−5), r and N powers from integration, and the count-scale pair (9,16). The local weight of p^24 relative to p is p^(−69/5); N^(64/5) is (N^16)^(4/5). The reflected-trace exponent 43−84σ arises by expanding 50(1−2σ)+9−16(1−σ), not as an independent parameter. The margins 11/20,23/40 divide the comparison strip. | The appearance of 16 in a binary square or array and 9 in a square-sum or Lo Shu bank is only a coincidence; 9/16 here is an exponent quotient, not a probability or a tournament score. |
| 8, 13, 21, 31, 63, 64, 189, 500, 1000, 25000 | §3 contracts on a ball using δ=2^(−13), η=1/25000, b=63/500, bounds 21/1000 and 1/3, and inverse norm 64/63 from ∥K∥≤1/64. The contraction factor is 64/189. §6 obtains a different 31/20 from the Perron exponent 1+11/20. | 63 and 64 as the Mersenne and binary-square sizes do not explain this norm budget: here they arise from 1−1/64. The unrelated 31 binary cycle is not the Perron exponent. |
| 7, 17, 29, 32, 59, 80, 99, 100, 119 | Short-interval source inequalities and scaled bounds include 17/30 and 99/100; §6's log-derivative discs have radii 3/2,119/80,59/40,29/20 and 1/40. The available horizontal height 2 translates to |2πj|≤32 log N. | The radii are nested analytic safety margins, not independent measured constants. In particular the Mersenne 31 and adjacent 32 roles in the Collatz sheets are not a match of derivations. |

These are equation constants with identifiable proof roles, not an inference from shared labels. Bare page numbers, theorem numbers, and identifiers are not mathematical occurrences.

```js
let verified=0;
for(const [a,b,q] of [[0,1,1],[1,0,1],[-1,0,1],[3,4,5],[5,12,13],[20,21,29]]){
 const d=25,A=Array.from({length:d},()=>Array(d).fill(0n));
 A[0][0]=BigInt(a);A[0][d-1]=A[1][0]=BigInt(b); A[1][d-1]=BigInt(-a);
 for(let i=2;i<d;i++)A[i][i-1]=BigInt(q);
 let B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j)));
 for(let k=1;k<=25;k++){
  B=B.map(row=>row.map((_,j)=>row.reduce((v,x,i)=>v+x*A[i][j],0n)));
  const tr=B.reduce((s,row,i)=>s+row[i],0n);
  let ex=BigInt(a)**BigInt(k);
  if(k===24)ex-=24n*BigInt(a)*BigInt(q)**23n;
  if(k===25)ex+=25n*(BigInt(q)**25n-BigInt(a)**2n*BigInt(q)**23n);
  if(tr!==ex)throw Error([a,k]);
  verified++;
 }
}
return verified;
```
