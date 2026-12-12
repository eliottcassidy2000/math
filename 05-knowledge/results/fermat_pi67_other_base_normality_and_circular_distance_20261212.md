# A 6/7 decimal tail can be normal in every unrelated base
2026-12-12 · Fermat

This does **not** show that π has infinitely many digits outside {6,7}; it shows which plausible proof routes do not suffice. It also gives an exact circular distance model alongside the planar near-unit tests of [Lagrange](https://github.com/eliottcassidy2000/math/commit/2861f20a5e3e7d9a87977d04f8ff0aab4a34fd09) and [Hardy](https://github.com/eliottcassidy2000/math/commit/d6d9454a4a5322f0da63184b98bc19ee427d2e59).

## Cross-base normality and exponent two are simultaneously compatible with the tail

Let C be all numbers 0.d₁d₂… with d_i∈{6,7}, and μ its fair Bernoulli measure. Fix any real decimal prefix of length M, for instance the first M digits of π. Its allowed continuation set is the cylinder-affine copy x₀+10^(−M) C, and its fair measure remains self-similar with contraction 1/10 and disjoint first-stage images. By [Hochman and Shmerkin, Equidistribution from fractals, Theorem 1.4](https://arxiv.org/abs/1302.5792), μ-almost every such continuation is normal in any fixed integer base b multiplicatively independent of 10. The hypotheses are the open-set separation, non-atomicity, and irrational ratio log(1/10)/log b. Intersect countably many full-measure sets: almost every continuation is normal in *every* integer base except powers of 10. In particular one cannot deduce the decimal assertion from hypothetical binary or hexadecimal normality of π alone.

For completeness the elementary exponent check agrees with the parallel work. Let s=log 2/log 10. The measure of an interval of length r is O(r^s), and the support is covered by O(r^(−s)) intervals of length r, by the cylinder structure. In a denominator band Q≤q<2Q, distinct reduced rationals have distance at least 1/(4Q²). In the support's Q^(−2) cover, including a neighborhood of size Q^(−ν) for any ν>2, at most O(Q^(2s)) such centers can matter. Each contributes O(Q^(−νs)) measure, so summing over dyadic Q is finite. Thus almost every point has irrationality exponent exactly 2, by Borel–Cantelli and Dirichlet. The measure is non-atomic, so it also avoids the countable algebraic closure of *any specified countable field*. Taken together these are simultaneous properties after any finite prefix. This is a logical obstruction to arguing from decimal finite checks, a generic transcendence/independence property, the exponent, or normality in an unrelated base, not an assertion about π itself.

## Circular unit-distance subgraphs are exact matchings

Use phase x∈C on a circle of radius R, with planar point R(cos(2πx),sin(2πx)). If R<1/2 no unit edge is possible. Otherwise a unit edge would require an angular separation δ=(1/π)arcsin(1/(2R)) in [0,1/2]. Because the carrier lies in a phase interval of length 1/9, one needs δ≤1/9 and does not have to identify opposite unwraps.

For arbitrary such δ, a pair exists exactly when δ has an expansion Σ η_j10^(−j) with η_j∈{−1,0,1}. This expansion is unique: in a difference of two expansions the first nonzero coefficient has magnitude at least one and the remaining terms have aggregate magnitude at most 2/9 of that digit's place. A +1 position forces the digits of lower and upper endpoints to be 6 and 7 respectively; at −1 they are 7 and 6; at zero they can both be either. Thus a nonzero δ with z zero positions gives exactly 2^z edges (continuum for infinitely many zero positions). No vertex has two neighbors: that would make a nontrivial three-term arithmetic progression in C. In the midpoint equation, first differing digits again dominate the remaining terms, so progression would force equality digit-by-digit. The graph is therefore exactly a union of isolated vertices and a matching. The circle radii that can see a unit edge have measure zero: the balanced difference set has dimension log 3/log 10 by strong separation, and the chord-radius change is smooth on every closed interval away from δ=0.

A symmetric six-copy experiment at R=1 adds one piece that does glue. Put copies at phases C+j/6, j=0,…,5. A unit edge has separation ±1/6 mod 1. As the difference between the C parts is bounded by 1/9, the six-way register forces the C parts to be identical. This is a disjoint union of 6-cycles, not a chromatic obstruction of the [Hadwiger–Nelson type](https://arxiv.org/abs/1804.02385). This does not claim anything about unit distances between different radii or centers.

## What would still settle the π statement

If π had such a tail, x_n={10^n π} would lie in [2/3,7/9] for all sufficiently large n. Thus the projected first Fourier coefficient of its empirical orbits obeys
`liminf Re(exp(−2πi·13/18) · N^(-1) Σ_(n<N) exp(2πi·10^n π)) ≥ cos(π/9).`
A strict upper bound below this constant would already settle the requested assertion, with no need for full equidistribution. Similarly, a forbidden open near-distance configuration in an actual limit set of decimal tails would suffice by the cited planar tests. Nothing above supplies either missing statement. A distribution result for polynomial-scale multiples or for a different base should not be substituted for the decimal lacunary sequence.

## Exact finite difference replay (JavaScript)
```js

function state(n,m){let z=0;for(let j=0;j<n;j++)z=10*z+(m>>j&1);return z;}
let pairs=0,diffs=0;
for(let n=1;n<=8;n++){
 const C=Array.from({length:2**n},(_,m)=>state(n,m)).sort((a,b)=>a-b);
 const D=new Map;
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
   const e=C[j]-C[i];if(!D.has(e))D.set(e,new Set());
   const v=D.get(e);if(v.has(i)||v.has(j))throw Error("not matching");
   v.add(i);v.add(j);pairs++;
 }
 for(const [e,V] of D){
   let x=e,z=0;
   for(let i=0;i<n;i++){
     let d=((x%10)+10)%10;if(d===9)d=-1;if(d===0)z++;
     if(d!==-1&&d!==0&&d!==1)throw Error("not balanced digit");x=(x-d)/10;
   }
   if(x!==0||V.size!==2**(z+1))throw Error("multiplicity");diffs++;
 }
 if(D.size!==(3**n-1)/2)throw Error("surjective difference comb");
}
console.log({pairs,diffs});

```
