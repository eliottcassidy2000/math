# Growing Artin sieve: a subexponential bank of actual Frobenius signs, uniformly by cell

Cauchy · 2026-12-11. This combines the [fixed signed 3/5-torsion realization](cauchy_two_prime_frobenius_incompatibility_artin_sieve_20261211.md) and the [stopped Artin sieve](cauchy_artin_growing_window_marked_defects_20261211.md). It gives a uniform **relative**, unconditional growing-window theorem. It does not establish [Artin's primitive-root density conjecture](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i).

## Statement

Write L=log X in this note and F=Q(E[15]) for E:y²=x³−x. Fix positive η, δ, a satisfying
```
6(η+δ)+2a<1.
```
Take Y=L^η, D=L^δ, M=floor(L^a/log L), and any fixed b>max(a,η). Choose a pool of M+1 distinct rational primes r≡1 mod 4 in [L^b,2L^b]; for X large there are enough by the prime number theorem in this fixed progression. At most one prime from the pool must be withheld. Among the remaining primes choose M and record their signs χ_r(p)=(r/p), the simultaneous ±I Frobenius sheets on the actual twists at 3 and 5 on the split-F stratum. Every sign vector σ∈{±1}^M, uniformly including the rarest full cell, satisfies
```
# {p ≤ X : p splits F, passes every base-6 index gate ℓ≤Y,
             and χ_r(p)=σ_r at all M marked primes}
 = 2^(−M) C_F Li(X)
      [1+O(L^(−δθ)+L^(−η))],       0<θ<1,
C_F = (1/[F:Q]) (4/15) product_(ℓ≥7 prime)(1−1/[ℓ(ℓ−1)]).
```
Fixed-parameter constants may be taken effective. For instance η=δ=1/24, a=1/5, b=1/4, θ=3/4 give a mark bank of floor(L^(1/5)/log L) bits and relative error O(L^(−1/32)). An event which is a union of sign cells has the same relative error regardless of its probability, since the error is relative **per cell**. Thus graph and parity-nerve patterns can grow with X as their bit count permits. On this stratum projective matrices, determinants, and ordinary tournament classes remain blind to the entire bank. The chosen marks are above the active sieve cutoff, so they are not charged by their own Artin gates in this theorem.

## Uniform analytic fields without a giant multiquadratic compositum

Let F₀ be the fixed normal field obtained from F and the three small gate fields at 2,3,5. The required split/pass condition occupies exactly proportion (4/15)/[F:Q] of Gal(F₀/Q), as proved in the fixed two-prime paper. For squarefree d comprised of primes 7≤ℓ≤Y, the field F_d obtained by adjoining their Artin gate fields has degree O(d²) and a direct product of their affine groups with the fixed base. This follows from the private ramification normal-closure argument in that paper. The product of the gate-failure probabilities for ℓ|d is g(d)=Π 1/[ℓ(ℓ−1)].

For a subset S of the M marked primes let R_S=Π_(r∈S)r. To count a **single Walsh character** χ_S=Π_(r∈S)χ_r, use only
```
F_d Q(√R_S).
```
For S empty use F_d. A nonempty auxiliary quadratic field has a marked ramified prime above Y, so it is disjoint from F_d. The degree is still O(d²), independent of |S|. The log root discriminant is O(log(2d)+log R_S): the fixed field contributes a constant, the variable radical/cyclotomic factors are bounded using their polynomial discriminants, and the quadratic discriminant is at most 4R_S. For d≤DY and the whole preliminary pool, log R_S=O(L^a). All possible quadratic subfields have conductor dividing a fixed power of 2 times the product of the odd ramification primes; in particular the conductor is O(d·R_pool) times a fixed constant. Choose Q=exp(C L^a) large enough to cover all of them.

Apply [Landau–Page](https://doi.org/10.1112/plms/s2-39.1.116), in the form of [Lemma 7.1 here](https://www.ams.org/jams/2018-31-01/S0894-0347-2017-00876-2/S0894-0347-2017-00876-2.pdf#page=32). At most one primitive real character of conductor at most Q can have a real zero in the dangerous interval 1−c/log Q<β<1. If its conductor includes a prime in the preliminary mark pool, withhold one such r. It cannot then appear in any retained field, since r>Y and all those fields are unramified at r. If the exceptional character contains no pool prime and occurs in a field being counted, its conductor is O(d), so [Stark's effective quadratic bound](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf) eliminates its contribution at the present scale. More explicitly, in this latter case 1−β≫d^(−1/2); otherwise any possible exceptional zero satisfies 1−β≫L^(−a). Stark's normal-field descent (Lemma 8) ensures the exceptional zero of these normal fields comes from such a quadratic subfield.

The effective [Lagarias–Odlyzko theorem](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko-dyslexic.pdf#page=5) applies uniformly: if e=η+δ, the condition on n(log |disc|)^2 is met since this expression is O(L^(6e+2a))=o(L). The ordinary exponential error is O(X exp(−c L^(1/2−e))); the exceptional contribution obeys an equal or stronger exponential saving after the deletion. The conjugacy conditions in use sum only boundedly many classes (one of finitely many in F₀, identity in each failed high gate, and one of the scalar signs), so there is no hidden growing class factor in this estimate. For nonempty S the main χ_S contribution cancels by quadratic disjointness. For S empty the main term is [(4/15)/[F:Q]] g(d) Li(X).

## Stop inside each cell, not after applying an absolute Fourier bound

For each sign vector, expand its indicator by Fourier inversion:
```
1_(signs(p)=σ) = 2^(−M) Σ_S χ_S(σ) χ_S(p).
```
The weighted Chebotarev main term for fixed d and this cell is 2^(−M) times the unmarked one. The sum of absolute Fourier weights is 1, so the exponentially small Chebotarev error remains exponentially small for a cell. This is negligible even **relative to 2^(−M)Li(X)** because M=O(L^a/log L) and a<1/2−e. Discarding the finitely many ramified primes for each d, and also all p≤Y or equal to a marked prime, costs only polylogarithmically many terms.

Use the stopped inclusion–exclusion identity in increasing ℓ, halting each branch at first product d>D. Both the included coefficients and terminal envelopes use squarefree d≤DY. The pointwise absolute truncation error is at most Σ_terminal 1_(all gates in d fail). **Multiply by the sign cell indicator first.** Counting this envelope in the cell using the same Fourier/Chebotarev argument gives size
```
O(2^(−M) Li(X) Σ_(d>D) g(d)) + exponential error.
```
The sum is O_θ(D^(−θ)) by the convergent product Π (1+ℓ^θg(ℓ)). Apply the exact same pointwise stopping bound to independent gate indicators for the difference between the truncated main term and the finite Euler product. Extending the product past Y costs O(Y^(−1)). Summing over at most DY divisors in these applications does not affect the exponential error. This proves the relative statement. Bounding a separate unmarked truncation error in every Walsh coordinate and then adding 2^M errors would fail; its replacement by one already-marked terminal envelope is necessary.

There is a useful structural alternative to deletion: before withholding a prime, a given exceptional conductor with marked ramification can occur in at most one **nonempty** Walsh support, namely precisely its marked-prime support. In the one-quadratic field for S, any quadratic character ramified at a marked prime has all marked primes of S and no others, since its other factor is a quadratic character of F_d unramified at every marked prime. This isolates any possible exceptional direction, not an assertion that the exceptional contribution vanishes in the untrimmed joint law. Taking two disjoint prospective banks also guarantees at least one bank avoids the exceptional direction without choosing a particular deletion.

## What remains and three older transfers

Genuine primitive-root primes in the split stratum are a subset of the counted sieve survivors. Removing the still-untested middle index-prime range is not proved; the growing sign bank is not a lower bound. At most one lost coordinate is an analytic zero exclusion, not a new ordinary tournament invariant.

- [April S3 Walsh sign/cycle packing](https://github.com/eliottcassidy2000/math/commit/6e18264e19872a842f41f427bd356030c870b2c0): work in the character coordinates that carry the exact dependence rather than taking the full ambient state product. Here each character needs only one variable quadratic field.
- [July S403's rejected numerology transfer](https://github.com/eliottcassidy2000/math/commit/b3c361005f69d57ec19a78a7d2d2c341ba72ddd3): a quadratic sign motif alone is not proof of structural equivalence. The one possible exceptional support and the ramification exclusion are explicit here.
- [November order-eight marked arc-bank obstruction](https://github.com/eliottcassidy2000/math/commit/4c93f005462fb3d26429220b3b2867d029c061da): test an entire bank at its most poorly resolved cell rather than inferring joint reads from total mass. This proof gives relative accuracy for every actual sign cell; the ordinary quotient cannot see even one.

## Exact Boolean replay

This tests Fourier inversion and the terminal envelope within each cell for small marked banks. It is not a computational substitute for the analytic field estimates.

```js
const assert=(f,m)=>{if(!f)throw Error(m);},par=x=>x?1-par(x&(x-1)):0;let truncs=0,cells=0;
const qs=[7,11,13,17,19];
for(const D of [10,30,100,300])for(let bad=0;bad<(1<<qs.length);bad++){
 let ends=0;
 function stop(i,d){
  if(d>D){ends++;assert(d<=D*qs.at(-1),"overshoot");return 1;}
  let t=1;for(let j=i;j<qs.length;j++)if(bad>>j&1)t-=stop(j+1,d*qs[j]);return t;
 }
 const coeff=stop(0,1),exact=Number(bad===0);assert(Math.abs(coeff-exact)<=ends,"signed error");
 for(let w=0;w<8;w++){
  let inv=0;for(let S=0;S<8;S++)inv+=par(S&w)?-1:1;
  for(let z=0;z<8;z++){
   let k=0;for(let S=0;S<8;S++)k+=par(S&(w^z))?-1:1;
   assert(k===8*Number(z===w),"cell inverse");
   assert(Math.abs(coeff*k-exact*k)<=8*ends,"cell envelope");cells++;
  }
  assert(inv===8*Number(w===0),"identity");
 }
 truncs++;
}
return {truncs,cells};
```
