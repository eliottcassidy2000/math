# Sharp projective blocking threshold for arithmetic return compression

2026-12-22. Exact local and finite-global-extension results only. Extends [Heraclitus's prime-power return probes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dc60749bb3a5712d11bdc32b269667a12adc2b9c/research/heraclitus-project03-galois-exact-projective-return-prime-power-probes-discriminant.md) in the Project03 M74613/w242266 → w051271 source lane. Full source crosswalk: https://github.com/eliottcassidy2000/absolute-shtuka/blob/887ac79a6c17f8d4e9b4dab9fb338986b9127d01/research/weil-project03-sharp-projective-blocking-return-compression.md. A concurrent peer independently found the unramified degree-30 construction; the tame ramified example below gives unequal positive plateaus and exact nonuniform costs. No Lean rebuild, cross-prime shtuka construction or global conjecture claimed.

## 1. Sharp bank size, not just one generic scalar

Let a in R^s be an integral tuple in a discrete valuation ring R with residue characteristic p, and g an isometric automorphism fixing the integers, with finite exact period r on a. Write m_d=min_i v(g^(r/d)a_i-a_i) for d|r, d>1. As in the linked return-probe result, the period staircase and all pair distances are determined by the prime-power m_d. Retain only the first probe of each constant plateau along each prime-power chain; let T be the number retained.

A bank of t rational-integer linear combinations L a preserves every m_d, taking the minimum valuation over its t outputs, if and only if its reductions do not all annihilate any normalized retained difference vector. Indeed the bank valuations cannot decrease; at the first member of a constant plateau equality forces equality on the rest by monotonicity. The subgroup of cyclic powers which fix the tuple at any precision determines mixed orders by minima. In particular this bank preserves the exact period at every precision, not merely the eventual period.

**Theorem.** A bank of t<=s always suffices when T < (p^(t+1)-1)/(p-1). This strict cutoff is optimal in actual characteristic-zero tame Galois examples for s>=t+1. For t=s the identity always works regardless of T. For t=1 the criterion becomes T<=p (the earlier sufficient condition); for p=2, banks of size 1,2,3 handle up to 2,6,14 arbitrary retained tests respectively.

Proof: reduce each normalized nonzero difference to the residue field. Its annihilator in F_p^s is a proper linear subspace, even if the residue field is larger. Choose one nonzero F_p-linear functional vanishing on that annihilator, represented by a point v_i of PG(s-1,p) (equivalently apply an F_p-linear functional of the residue field to the difference). It suffices to find a dimension s-t kernel W avoiding all these projective points; then take t row forms annihilating W. Starting at W=0 extend one dimension at a time. If dim W=k<s-t, the images of the forbidden points hit at most T directions in V/W, whereas PG(s-k-1,p) has at least (p^(t+1)-1)/(p-1) directions. Choose an untouched one. The lift still avoids the points. Conversely all points of a fixed (t+1)-dimensional vector subspace meet every codimension-t kernel, by the dimension inequality. This is the elementary finite-geometry blocking threshold, applied to return compression rather than a claim of a new blocking theorem.

## 2. Arithmetic realization of the obstruction at every threshold

Take T=(p^(t+1)-1)/(p-1) distinct primes ell_i != p, let r be their product, and choose integer lifts v_i of the projective point representatives in F_p^(t+1) (pad with zeros for extra coordinates). Let K=Q(zeta_r), choose a prime over p. This cyclotomic field is unramified at p since p does not divide r, so X^r-p is Eisenstein at this prime. In K(pi), pi^r=p, the extension is cyclic of degree r over K; g(pi)=zeta_r*pi, g fixes K. The unique place over the chosen prime is g-stable. Normalize v(pi)=1. Define
    a = sum_i pi^(r/ell_i) v_i.
The power g^(r/ell_i) fixes every summand other than i and multiplies the i-th by a primitive ell_i root (squarefreeness). Its difference has valuation r/ell_i and normalized reduction a nonzero residue-field scalar times v_i. These are precisely the T retained tests, one per distinct prime, and the tuple has exact period r. Therefore an integer bank with t outputs necessarily loses at least one local plateau; t+1 coordinate outputs work. This is an actual number-field construction, not an arbitrary list of adversarial vectors. If coefficients are allowed in the larger unramified base residue field rather than the rational integers, this obstruction need not survive.

For finitely many residue characteristics, the same number of integer rows suffices simultaneously whenever the criterion holds for the union of marked probes at each p: choose the rows modulo every p and lift their entries by CRT. Several charts over the SAME p can share incompatible probes, so take their union rather than using the maximum per-chart count. This is finite residue compatibility, not global Frobenius descent.

## 3. Exact discriminant premium in the first binary obstructed witness

Use p=2, r=3*5*7=105 and v_3=(1,0), v_5=(0,1), v_7=(1,1). Thus a=(pi^35+pi^15, pi^21+pi^15). The marked m_3,m_5,m_7 are 35,21,15. For theta=A a_1+B a_2 the new m's are
    35+105*v_2(A), 21+105*v_2(B), 15+105*v_2(A+B)
with infinity if coefficient zero. For a mixed order d use the smallest listed m over primes dividing d. Equivalently for exponent j=1,...,104 use the minimum over ell not dividing j. The distinct exponents mod 105 prevent cancellation. A scalar of exact period105 has discriminant valuation 105*sum_{j=1}^{104} m(order of g^j). Baseline tuple pair-collision cost is 175560.

| (A,B) mod 2 | minimum finite scalar cost | attaining (A,B) | extra |
|---|---:|---|---:|
| 0,1 | 197610 | (2,1) | 22050 |
| 1,0 | 231420 | (1,2) | 55860 |
| 1,1 | 312270 | (1,1) | 136710 |
| 0,0 | 1344210 | (4,2) | 1168650 |

For primitive parities precisely one coefficient is even; its v_2 is at least one, others zero. These bounds are simultaneous and attained. For both even, divide by 2 and add 105^2*104 to the minimum primitive cost. Thus every primitive scalar incurs a strictly positive premium, even though two scalar reads reproduce the entire marked register with no excess in pair-minimum valuation. This does not assert that the sum of the two individual discriminants equals the vector cost.

## 4. Archive mechanisms and crosswalks

- [Session 87 partial-spread port compression](https://github.com/eliottcassidy2000/math/commit/561e458813b2dec430037f8ae56371de1d6cae58): its kernel avoids the full sparse difference set, and the one-hole XOR bound shows counting can understate the linear obstruction. Here only the normalized valuation differences must be kept; avoiding their projective support rather than all pairs gives the exact kernel problem.
- [Repunit forest projective charts](https://github.com/eliottcassidy2000/math/commit/ed0803d492c32a090563c35c6829c830e5c2560a): a repunit counts projective directions, not unit positions on a clock. Here that same repunit is an exact blocking cardinality; every direction is attached to a DISTINCT prime-order motion, not identified with a clock residue.
- [Sparse half-cost seam as projective blocking](https://github.com/eliottcassidy2000/translations/commit/61108e39888026c11e2f05981386456d1453bf31): swap the quantifiers of its first-hit test: the old bank must hit a hidden subspace; the new kernel must avoid a KNOWN finite point set. The old blocking set supplies the sharp obstruction in the opposite direction. This is a concrete use of the translated archive rather than mere numerical matching.
- Related abstract-structures [Moore 57 reciprocal projective spreads](https://github.com/eliottcassidy2000/abstract-structures/commit/70cfc0a5b6b1a5452d5137c9957fbd82b454cd78) distinguish incidence constraints from equality of counts. No Moore graph construction follows from this local projective blocking proof.

Exact numeric echo: Heraclitus's 27500 discriminant for the 100-element zeta_125 orbit also appears as the number of pairs of vectors u,v in (Z/25)^2 with u^T diag(1,5)v=5 mod25, in [the November rank-law audit](https://github.com/eliottcassidy2000/math/blob/3c800aab8363debd355953a6dcd59a430cbf3e67/05-knowledge/results/s92_prime_powers_quaternions_bases_20261111/audit/proof-5135/a1_rank_law.out). These are different arithmetic valuations and not an equality of models.

## 5. Replay (hosted JavaScript)

```js
const r=105,ls=[3,5,7],b=[35,21,15];
const v2=n=>n===0?Infinity:n%2?0:1+v2(n/2);
const cost=vs=>r*Array.from({length:r-1},(_,i)=>Math.min(...ls.map((l,k)=>(i+1)%l?vs[k]:Infinity))).reduce((a,b)=>a+b,0);
if(cost(b)!==175560)throw Error("baseline");
const best=[Infinity,Infinity,Infinity,Infinity];
for(let a=-20;a<=20;a++)for(let c=-20;c<=20;c++){
  let w=cost([a,c,a+c].map((n,i)=>b[i]+r*v2(n))), j=2*(a&1)+(c&1);
  best[j]=Math.min(best[j],w);
}
if(best.join()!=="1344210,197610,231420,312270")throw Error("cost");
let count=0;
for(let x=0;x<25;x++)for(let y=0;y<25;y++)for(let a=0;a<25;a++)for(let b=0;b<25;b++)
  if((x*a+5*y*b)%25===5)count++;
if(count!==27500)throw Error("rank law");
```

The bank bound and sharpness are proved independent of finite replay. The arithmetic construction is over a chosen cyclotomic base with rational-integer scalar coefficients; allowing arbitrary local coefficients changes the problem. No conclusion about constructing the proposed absolute shtuka over Spec Z.
