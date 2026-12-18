# Henriksson's degree-25 Selberg example: an orthogonal clock and an equation index

Source: [Adam Henriksson, A counterexample to the generalized Riemann hypothesis for the full Selberg class](https://hexagonmath.org/pdf/2612.03876v1), especially §§2–5; [Lean artifact record](https://doi.org/10.5281/zenodo.25378276). The paper reports a Lean verification. I read the PDF and checked the finite calculation below, not the independent build or the assumptions of the entire Lean development. The claimed disproof concerns the **full Selberg class**, not the Dirichlet GRH posed by the tournament project, or the ordinary Riemann hypothesis.

## Exact finite transfer: the local factors are orthogonal clocks

For any integer d≥3, write a=sqrt(1−t²). On the ordered basis e₀,…,e_(d−1), define U_t by
`U_t e₀ = t e₀ + a e₁`, `U_t e_(d−1) = a e₀ − t e₁`, and `U_t e_j=e_(j+1)` for 1≤j≤d−2. This matrix is real orthogonal for −1≤t≤1. Its characteristic denominator det(I−XU_t) is exactly the paper's family at d=25:
`P_t(X)=(1−tX)−X^(d−1)(X−t)`.
To see the determinant, first use X formal near zero and eliminate the unbranched states e₂,…,e_(d−1). The returning amplitude along the chain is delayed by d−1 factors of X, so the resulting two-state determinant is (1−tX)(1+tX^(d−1))−a²X^d, which simplifies to P_t. Orthogonality gives the unit circle for its roots, including endpoints, where the two-state coupling becomes zero.

The first d−2 traces are **exactly** t^k, the same as a one-state mark. The first two differences are
`tr U_t^(d−1)=t^(d−1)−(d−1)t` and `tr U_t^d=t^d+d(1−t²)`.
These follow from −log det(I−XU)=Σ tr(U^k)X^k/k. At t=0 the device is one full d-cycle. At t=−1 it splits into a single negative loop and a positive (d−1)-cycle. For d=25 this means 23 initial power-sum moments agree exactly with the one-state mark, the 24th distinguishes every nonzero t, and the 25th distinguishes t=0. This is an exact version of the [named tournament GRH archive's insistence on a read that sees all relevant modes](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/primitive_cube_tournament_grh_20261208.md). It is not an equivalence between those Dirichlet characters and this local orthogonal matrix.

## Equation constants and archive connections

| Source constants | What they do in the proof | Cross-index, not a proof step |
|---|---|---|
| 25; gamma slope 25/2; 24 and 11,12 | Radial dimension 25, radial Jacobian t^24, first-coordinate density proportional to (1−u²)^11, giving decay power 12 by endpoint integration by parts. In general for odd d=2k+3 these numbers are d−1,k,k+1. The source's first two local terms use the resulting 24/25 clocks. | The 11 is structural, but it comes from d=2·11+3, not an 11-adic input. The exact {2,3,11} aliquot echo is σ(11²)=133 and s(11²)=12. |
| N², N^25, N^−1, r^−15, 3/5, N^30 | The radius n^(1/25)/N² meets R=N^−1 at n=N^25. Raising the radius to −15 gives n^−3/5 times N^30. | s(16)=15, the odd/even edge at the [odd-square archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/odd_square_20260921_synthesis.md) is a distinct construction; it also remembers both square roots. |
| 4/5, 1/5, −5, −10, and moments 9,10 | A prime displacement of order X^(4/5) gives relative radius shift O(X^−1/5). With d=25 that is r^-5 N^-10. The weight 15 against Jacobian 24 leaves power 9; a derivative costs one more, yielding powers 9 and 10 against decay 12. The small-radius bound gives R^5=N^-5. | 25=5², but this exponent balance is between a weight and a prime-window power, not a sum-of-squares identity. |
| 9, 16, 32, 64/5 | Prescribe N^9 prime marks near N^16, in an interval of length N^(64/5). Two marked primes multiply to more than N^32, above the N^25 truncation. So the retained terms are k^25 and a single marked prime times k^25. | 9+16=25 and 9/16=(3/4)² give the 3–4–5 square echo. Here the quotient comes from number of marked primes divided by the logarithmic scale, not from Euclidean geometry. |
| 11/20, 23/40, 9/16, 1/80, 32, 16 | The two vertical edges are exactly 1/80 from 9/16 and give exponent ±1/5. The spacing is 2π/(16 log N); radii are 1/(16 log N); the |2πj|≤32 log N cut keeps centers within imaginary height 2. | The 11 in 11/20 is a choice of bounding rectangle, unlike the 11 in the Fourier density. |
| −5/2, −16/5, −4, −3 | Error tiers for the truncated Mellin correction, gamma-tail truncation, omitted k-power tails, and replacement of the prime block by a common size. They are estimates with slack, not arithmetic invariants. | The [prime-pair Mellin model](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/research/grh-tournament-prime-pair-mellin-symbol-and-sharp-defect.md) also isolates a residual after an explicit model; here the residual has a proved small bound in the indicated box, unlike the archive's open actual-prime residual. |
| 64/63, 1/63, 1/8, 1/40, 21/1000, 1/3, 1/10, 64/189; 2^−13, 1/25000, 63/500 | Concrete contraction envelopes, not invariants. 64 and 63 arise from ||K||≤1/64, giving the Neumann norm 64/63 and the suppressed unit correction 1/63; 64/189 multiplies the Lipschitz estimate 1/3. Others budget the nonlinear higher terms or quote a ball radius. | The factor 63=3²·7 and 64=2⁶ belong to the neighboring integers here, not a CRT phase used in the proof. |
| 17/30, 1/10, 99/100, 4/5 | A published prime-count range covers the prime window used here. The paper separately derives the count on the no-off-line-zeta-zero branch for its Lean proof. | This is a uniform *count on the marked cell*, not a bound on Gilbreath or the Cramér scale. |

The stable aliquot link at the local endpoint is `s(24)=36=6²` and `s(25)=6`; both involve the exact consecutive dimensions 24 and 25, but do not explain the Fourier bound. In the [archived aliquot Vieta carrier](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/04-computation/vieta_perfect_aliquot_carriers_s644.py), the actually transferable method is to preserve the full divisor function before subtracting. For example σ(33²)=σ(3²)σ(11²)=13·133=1729, and s(33²)=640. In the degree-25 proof it is the full local denominator before taking log that preserves the higher power marks. Product-then-log and product-then-subtract are different operations. The exact shared feature is that a first coefficient or an isolated common number is insufficient to determine the later register.

## The exact tournament-GRH bridge in §6

The paper's integrated prime-count argument uses the **same Mellin denominator s(s+1)** as the archived primitive-cube tournament ramp. This is more than shared numerals. Write R(x)=Σ Λ(n)(x−n)_+. Section 6 takes R(x+h)−2R(x+h/2)+R(x), whose coefficient at n is the nonnegative midpoint tent (zero outside the interval). Its pole main term is h²/4. Thus the numbers 1,−2,1, half the interval, and 4 all encode the switch from one smooth ramp to a compact window. For comparison the archive's dyadic quotient uses (2^s−2)/(s(s+1)) before a band average. Keeping the numerator is decisive: the first kernel is used to lower-bound unsigned prime counts; the archive needs cancellation of signed primitive character sums and cannot use positivity in the same way.

In the article's conditional prime-count route, the line 11/20 produces the integrated error x^(31/20), while h=x^(4/5) gives h²=x^(32/20). That is one twentieth of exponent room. The 1/8 lower tent mass, 1/4 lower Mangoldt mass and final 1/16 prime-count constant come from successively reserving error slack, dividing by the tent height h/2, removing prime powers, then allowing log(2x)≤2log x. The trigonometric 3,4,1 coefficients are instead the exact nonnegative square 2(1+cos u)², used to exclude zeros on Re s=1. The contour radii 3/2,119/80,59/40,1/40,29/20 are nested analytic margins about 2+it: 119/80<3/2, 59/40<119/80, and 29/20+1/40=59/40. They are not resonance periods.

## Replay

```javascript
function bin(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a}
function s(n){let z=0;for(let k=1;k<n;k++)if(n%k===0)z+=k;return z}
if([9,16,24,25,121,1089].map(s).join()!=='4,15,36,6,12,640')throw Error('aliquot')
const d=25;
function mul(A,B){return A.map(row=>B[0].map((_,j)=>row.reduce((z,a,k)=>z+a*B[k][j],0)))}
for(const t of [-1,-.6,0,.6,1]){
 const U=Array.from({length:d},()=>Array(d).fill(0));U[0][0]=t;U[1][0]=U[0][d-1]=Math.sqrt(1-t*t);U[1][d-1]=-t;
 for(let j=1;j<d-1;j++)U[j+1][j]=1;
 let V=U;
 for(let k=1;k<=d;k++){
  let x=t**k;if(k===d-1)x-=(d-1)*t;if(k===d)x+=d*(1-t*t);
  if(Math.abs(V.reduce((z,r,i)=>z+r[i],0)-x)>1e-10)throw Error([t,k])
  if(k<d)V=mul(V,U)
 }
}
return {shortTraceChecks:125,aliquotWitnesses:6}
```
