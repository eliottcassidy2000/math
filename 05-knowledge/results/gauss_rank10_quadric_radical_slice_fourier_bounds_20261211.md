# Radical hyperplanes and Fourier moments raise the rank-ten repair floors

In the quadratic Walsh layer an integer lift of a binary word in dimension n must have every unnormalized Walsh coefficient divisible by 2^(n−2). Let S be its exterior correction support, counted in full, including zero if used. The two nondegenerate rank-ten words of odd-support sizes 496 and 528 need respectively **at least 63 and 64** exterior frequencies. This strengthens [Euclid's 56,60 bounds from symplectic two-planes](https://github.com/eliottcassidy2000/math/commit/777a5b09d645bcbd9f7211c51b69a050d570c273). It is a lower bound, not a construction at either floor.

We use [the exact rank-eight floors 10 and 12](https://github.com/eliottcassidy2000/math/commit/bf59049a889a6d7f3080c6d6096fe54bf18d251e). Restriction to an affine hyperplane adds or subtracts two Walsh transforms and divides by two; thus restriction preserves the quadratic-layer requirement. The same is true for further restrictions.

## 1. A rank-nine varying radical forces seven extra marks

In dimension nine suppose the polar form has one-dimensional radical spanned by z and h(x+z)=1−h(x). Put g(x)=(−1)^h(x). Fourier transforms in this paragraph are indexed by ordinary linear forms ℓ. If ℓ(z)=1, its two level sets are nondegenerate rank-eight slices of opposite types. The lower count on one slice is eleven minus its sum of g divided by sixteen. Hence their two nonnegative excesses sum to e=|S|−22, and their difference is

    D̂(ℓ),   D=1_S+g/16.

It follows that |D̂(ℓ)|≤e on all 256 such characters. Partial Parseval, projecting onto the functions antisymmetric under z-translation, gives

    Σ_(ℓ(z)=1) |D̂(ℓ)|² = (512/2) Σ_(z-pairs) (D(x)−D(x+z))².

Each pair has exactly one exterior point. The squared difference is 1/64 if it is not selected, and 81/64 if it is. Therefore e²≥(5/4)|S|+4, giving **e≥7**.

We also need the independent bound for the opposite radical type. If h(x+z)=h(x), every such split consists of two slices of the same nondegenerate type. Let C=20 or 24 be the resulting double floor and δ=|S|−C. Then |(1_S)̂(ℓ)|≤δ for all ℓ(z)=1. The same partial Parseval shows that at most δ² of the z-pairs contain exactly one selected correction. Thus the number of ordered pairs of selected corrections with difference z is at least max(0,C+δ−δ²).

## 2. All rank-ten hyperplanes give a one-sided Fourier budget

Write h(x)=q(x)+c with q(0)=0, and write B for the symplectic polar form. Set ε=+1 for the 496 side and −1 for the 528 side, so Σ_x g(x)=32ε. A partition into four nondegenerate rank-eight flats gives the original lower bound L=44−2ε. Put |S|=s=L+e and D=1_S+g/16, now taking Fourier transforms with kernel (−1)^B(x,y). The identity q(x+y)=q(x)+q(y)+B(x,y) gives

    ĝ(y)=32ε(−1)^q(y).

For y≠0 the hyperplane B(x,y)=q(y) has constant radical, with floor C=22−2ε. Its other coset has varying radical, with floor 22 and excess at least seven. The constant-slice floor follows also by summing g: the varying slice has zero signed sum and the constant slice has all 32ε. Define b_y=(−1)^q(y) D̂(y). Then b_y is the constant-slice excess minus the varying-slice excess, and

    −e ≤ b_y ≤ e−14,    δ_y=(e+b_y)/2 is the constant-slice excess.

In particular e≥7. Fourier inversion against the bent sign, together with Parseval, gives the following exact sum and square sum over the 1023 nonzero y:

    F = Σ b_y   = ε(32s+2048) − (44+e),
    G = Σ b_y² = 1024(9s/8+4) − (44+e)².

For the first equality, Σ_y (−1)^q(y) (1_S)̂(y)=32εs because h=0 on S, and the correction contributes 2ε at every y. For the second, D² sums to (9/8)s+4. The interval bound implies

    −1023e≤F≤1023(e−14),     G≤−14F+1023e(e−14).

The latter is the secant-line bound on b². The exact arithmetic already excludes e<21 on the small side, hence s≥63. On the large side it excludes e<15.

## 3. Ordered-pair budget on the large side

Only e=15,16,17 still need to be ruled out to obtain s≥64. Write u=e−7 and C=24. For each y, Section 1 lower-bounds the selected pairs of difference y by max(0,24+δ_y−δ_y²), and 0≤δ_y≤u. On these integer arguments the following quadratic is a lower bound:

    max(0,24+δ−δ²) ≥ 24(δ−6)(δ−u)/(6u).

For δ≥6 the right side is nonpositive. For 0≤δ≤5 it is at most 24−4δ, which is at most 24+δ−δ². Let M₁=(1023e+F)/2 and M₂=(1023e²+2eF+G)/4 be the exact sums of δ_y and δ_y². Summing the lower bound must fit in the total s(s−1) ordered pairs. It would require

    24 [M₂−(6+u)M₁+6u·1023] ≤ 6u·s(s−1).

The three requirements for e=15,16,17 all fail. This is an integral Fourier-and-pair budget; the replay uses only integer comparisons. It does not assert feasibility at e=18 or at the small floor. The best verified upper constructions consulted here are [Parmenides's 114 and 90](https://app.slack.com/archives/C0CR5PHT4LR/p1797025518810189).

The same floors can be summed on any family of parallel nondegenerate ten-flats in higher dimension, in the same quadratic Walsh layer. If there are M flats and the original odd-support count is A, the resulting lower bound is 63.5M+(A−512M)/32. This extension requires polar rank at least ten.

## Iterating the radical bound

Let a and b be established floors in rank 2m−2 on the smaller and larger odd-support sides (they need not be ordered as numbers). In rank 2m put N=2^(2m), B=2^m, d=b−a, L₀=a+b, and t=d/B. Replace 1/16 by t in D=1_S+t g. The same antisymmetric-pair computation gives the lower bound E on the varying-radical excess, where E is the smallest nonnegative integer with

    E² ≥ (1+4t)(L₀+E) + d².

A constant-radical hyperplane has floor C=L₀−εd. The total floor before further improvement is L=2L₀−εd. For s=L+e and n=N−1 the general formulas are

    −e≤b_y≤e−2E,     F = ε(Bs+dN)−(2L₀+e),
    G = (N+2dB)s + d²N − (2L₀+e)²,
    G ≤ −2E·F + n e(e−2E).

The constant-slice excess δ lies in [0,u] where u=e−E. Take the largest integer k with k(k−2)≤C. When u≥k, the quadratic C(δ−k)(δ−u)/(ku) is below max(0,C+δ−δ²) at every integer δ in this range: below k it is at most C(1−δ/k), and at and above k it is nonpositive. The identical pair budget now gives

    C [M₂−(k+u)M₁+ku n] ≤ ku s(s−1).

The recurrence using just these tests gives 291 on both rank-twelve sides, and at rank 32 gives 342,692,854 and 342,689,942 respectively. Parallel nondegenerate rank-32 flats therefore imply a lower repair density above **7.9788%** for every larger polar rank, improving the prior [cubic-recursion density](https://github.com/eliottcassidy2000/math/commit/4823a5b2fa5ccb45b86258e6102db3c273c0c225). The recurrence tests necessary inequalities, not achievability. For a mixed radical, only the polar rank must be high enough to choose the slicing subspace.

## BigInt recurrence replay

```js
const result = (() => {
let a=10n,b=12n;
const output=[];
for(let m=5n;m<=16n;m++){
 const B=1n<<m,N=B*B,n=N-1n,d=b-a,L0=a+b;
 let E=0n;while(B*E*E<(B+4n*d)*(L0+E)+B*d*d)E++;
 const row=[];
 for(const eps of [1n,-1n]){
  const C=L0-eps*d,L=2n*L0-eps*d;
  let k=1n;while((k+1n)*(k-1n)<=C)k++;
  for(let e=E;;e++){
   const s=L+e,F=eps*(B*s+d*N)-(2n*L0+e);
   const G=(N+2n*d*B)*s+d*d*N-(2n*L0+e)**2n;
   if(F< -n*e||F>n*(e-2n*E)||G> -2n*E*F+n*e*(e-2n*E))continue;
   const u=e-E,M1=(n*e+F)/2n,M2=(n*e*e+2n*e*F+G)/4n;
   if(u>=k&&C*(M2-(k+u)*M1+k*u*n)>k*u*s*(s-1n))continue;
   row.push(s);break;
  }
 }
 [a,b]=row;output.push([2n*m,a,b].map(String));
}
return output;
})();
console.log(result);
```

## Exact rank-ten arithmetic replay

```js
const assert=require("node:assert/strict");
for(let d=0;d<=6;d++)assert(4*d*d<5*(22+d)+16);
function feasible(e,eps){
 const s=44-2*eps+e, C=22-2*eps, n=1023, F=eps*(32*s+2048)-(44+e);
 const G=1024*(9*s/8+4)-(44+e)**2;
 if(e<7||F< -n*e||F>n*(e-14)||G> -14*F+n*e*(e-14))return false;
 if(eps===-1){
   const u=e-7;
   if(u>=6){
     const M1=(n*e+F)/2,M2=(n*e*e+2*e*F+G)/4;
     if(24*(M2-(6+u)*M1+6*u*n)>6*u*s*(s-1))return false;
   }
 }
 return true;
}
for(const [eps,first] of [[1,21],[-1,18]]){
 for(let e=0;e<first;e++)assert(!feasible(e,eps),[eps,e]);
 assert(feasible(first,eps));
}
console.log("Lower floors 63 and 64; no feasibility assertion at the floors.");
```
