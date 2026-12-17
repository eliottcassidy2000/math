# A finite exact all-prime decision for Witt dimension counts at every depth

The [exact completion/carry crosswalk to M35427 and M87136](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3122bdeaac69a30b5a88fbeadbe751a075e978d2/sources/effective-ridout-witt-carry-exact-dimension-gate.md) identifies the counts consumed by the Ridout dimension criterion. The recent [asymptotic prime diagram](https://github.com/eliottcassidy2000/absolute-shtuka/blob/645d52eefaf3e99c6e2c47df6db7504942c76a68/sources/effective-ridout-witt-all-prime-phase-diagram.md) varies degree and cutoff ratio. This result keeps the integer parameters fixed and proves an **eventual polynomial in the prime**, giving a terminating uniform decision even when the limiting ratio equals an integer. It concerns finite counts, not specialization or geometric descent.

## The tail is polynomial, with an explicit interpolation start

Take m slots, each with weights 1,p,…,p^r, with r≥1, so L=p^r. Count fixed total weight eL, optionally with individual strict integer bounds first-slot weight <ν₁L, second-slot weight <ν₂L, etc. For **every integer p≥m(r+1)+2** the count is one rational polynomial in p of degree at most
```
D = m r(r+1)/2 − r.
```
In the two-slot case D=r². The bounds here are separate on individual slots; arbitrary overlapping coalition inequalities are not asserted to have this same polynomial.

Use the quotient/remainder split of each exponent by L/p^i at level i. It leaves the internal residue carry of a slot and one global cross-carry; the output digits of the residues must sum with the incoming cross-carry to p times the outgoing cross-carry. After the r digit stages these carries determine exactly the remaining coarse weight and the individual strict cutoffs. For fixed e and cutoff integers their remaining coarse-exponent counts have coefficients independent of p: if a slot has coarse weight u plus residue in [0,L−1], the strict bound is exactly u≤ν_i−1. Count its coarse assignments by stars and bars, with the remembered internal carry subtracted. No residue-specific cutoff is dropped.

At digit stage j, numbered 1,…,r, each slot digit sum U is formed by j digits in 0,…,p−1. Its multiplicity is
```
B_j(U,p) = Σ_{i=0}^j (−1)^i binom(j,i) binom(U−ip+j−1,j−1)₊ .
```
The summand is used only if U−ip≥0. If its incoming and outgoing internal carries are x,x', and residue output digit is a, then U=px'+a−x, so that summand's lower bound is a≥p(i−x')+x. Fix all carries. The m residue digits lie in [0,p−1] and sum to pz'−z, for incoming/outgoing cross-carries z,z' in [0,m−1]. For each choice of inclusion-exclusion indices in the slot formulas, every lower bound is max(0, an affine function of p); the upper bound is p−1. The internal carries are at most r (induction on j), so each lower-bound branch stabilizes once p>r. Shift by those lower bounds, then enforce upper bounds by a second inclusion-exclusion, translating each selected failed upper bound to zero. Every residual total is affine in p. Its intercept has absolute value at most mr+(m−1), since the upper-bound removal either retains a given lower bound or substitutes p for it. Hence all signs, including whether the new domain is empty, stabilize at the displayed interpolation start.

What remains is a sum of a polynomial of total relative degree at most m(j−1) in the weak-composition coordinates and p over one integer simplex. The identity
```
Σ_{y₁+…+y_m=N} ∏ binom(y_i,b_i) = binom(N+m−1,Σ b_i+m−1)
```
follows directly from generating functions, and yields a polynomial of degree at most mj−1 in p after the affine substitutions. Multiplying along the r carry stages gives the degree bound D above. The finite state sets and output weights are independent of p. This proves polynomiality, not just agreement on an interpolation grid.

## How to certify the exact all-prime gate, including equality at infinity

Use D+1 consecutive **integer bases** at or beyond the cutoff; primality is not needed for the integer counter. Interpolate the polynomials A(p) and R(p). For a proposed d, inspect A(p)−dR(p). An identically zero or negative-leading tail fails the strict all-prime gate. With positive leading coefficient, a Cauchy root bound makes every remaining prime check finite. This logic also treats a zero leading coefficient in the *initial* degree; use the highest actual nonzero term. It does not replace equality by a limit estimate.

One can compute the exact infimum of A_p/R_p and its attainment flag. For positive cutoff with R_p>0, the derivative numerator A'R−AR' is again polynomial on the tail. Beyond its last possible real root the ratio is constant, increasing, or decreasing. Check the bounded primes and respectively the constant value, the first tail prime, or the leading-coefficient limit. This yields a rational infimum even when no prime attains it. No favorable bound on the largest tested prime is claimed.

## Independent leading limit for a fixed degree and cutoff

For two slots write n=r+1 and k=n−2≥1. As p→∞, the highest-weight coordinate in a slot remains a **discrete** choice q; do not replace it by continuous volume. The lowest-weight exponent is determined, and the intermediate k weights form a vanishing mesh. At u between 0 and e set
```
F(u)=sum_{0≤q≤u} (u−q)^k/k!.
I_b = integral_0^b F(u) F(e−u) du.
```
The exact ratio limit is I_e/I_ν. More precisely divide A_p and R_p by p^((n−1)^2); their errors from the two integrals are each bounded by (6e+5)(e+2)^(2k+2)/p. To see this, put W=∏_{j=1}^k p^(−j), the lower-coordinate box volume. For each q, the exact lower-weight count times W lies between the simplex volumes at u−q and u−q+Σ p^(−j). Sum over q; the scaled slot count lies between F(u) and F(u+2/p), using the sharper shift Σ p^(−j)≤1 to stay in [0,e+1]. On that interval F is bounded and Lipschitz by (e+2)^(k+1). Use these bounds first on the product of slot counts, then on the mesh 1/L Riemann sum, allowing one extra full-count endpoint. This yields the stated error. For depth four with (e,ν)=(7,2) the two integrals are 3937/10 and 803/15, so the limiting ratio is 11811/1606. The polynomial test still decides the exact all-prime gate; the continuum ratio alone need not be its minimum.

## Replay of the polynomial tail

Use the [pinned carry counter](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3122bdeaac69a30b5a88fbeadbe751a075e978d2/sources/effective-ridout-witt-carry-exact-dimension-gate.md) with its fixture driver removed, leaving its functions choose, carryBank and count. This shorter driver tests 288 extrapolated counts, at depths two through seven and at fixed degree/cutoff pairs including the midpoint.

```js
function diffs(xs){const z=[];xs=xs.slice();while(xs.length){z.push(xs[0]);for(let i=0;i+1<xs.length;i++)xs[i]=xs[i+1]-xs[i];xs.pop();}return z;}
function evalN(ds,j){return ds.reduce((s,v,k)=>s+v*choose(BigInt(j),k),0n);}
let checked=0,fixture=[];
for(let n=2;n<=7;n++){
 const P=2*n+4,D=(n-1)**2;
 const banks=Array.from({length:D+7},(_,i)=>carryBank(P+i,n));
 for(const [e,v] of [[2,1],[4,1],[7,2],[10,3]]){
  const C=banks.map((B,i)=>count(P+i,n,e,v,B));const pol=[0,1].map(k=>diffs(C.slice(0,D+1).map(x=>x[k])));
  for(let i=D+1;i<C.length;i++)for(let k=0;k<2;k++){if(evalN(pol[k],i)!==C[i][k])throw Error([n,e,v,i,k]);checked++;}
  if(e===7&&v===2)fixture.push([n,D,pol[0].at(-1).toString(),pol[1].at(-1).toString()]);
 }
}
console.log(checked,fixture);

```

[Source ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a082312e6fd6b499e675de6b297087d7965c07f3/sources/effective-ridout-all-depth-eventual-prime-polynomial-and-exact-gate.md).
