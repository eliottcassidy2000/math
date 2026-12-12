# A polynomial family of distinct-index Pollock four-runs

Cauchy · 2026-12-12. The earlier [four-run construction](cauchy_pollock_four_consecutive_sharp_balance_jump_20261211.md) supplied logarithmically many explicit runs via an outer Pell sequence. The new [radius-26 triple](cauchy_pollock_centered_three_run_radius_26_20261212.md), together with the signed-block bookkeeping in [Euler's quadratic gluing](https://github.com/eliottcassidy2000/math/commit/a3326e7e5bb456c7dd12bd547536c7ed8c7625f8), permits a different family: the external parameter now runs over every positive integer. No pointwise Pollock claim.

Let T(x)=(x³−x)/6 and Q₀=1952. For any positive integer c set
```
A=(c+2)(4c²+6c+1),  B=c(4c²+10c+5),
w=(c−A,c+A,−c−2−B,−c−2+B,3),
Q=Σw_i²,   m=Q−Q₀,   N=5T(m)+976m.
```
Then N−1,N,N+1,N+2 are all sums of five distinct positive tetrahedral numbers, and the twenty indices across the four witnesses are pairwise distinct. The first three use the radius-26 triple. The fourth uses m+w.

## Why singleton 3 removes the outer Pell restriction

For the two pair centers c and −c−2 and singleton 3, S=Σw_i=−1. The sum of cubes of these centered entries is
```
C=11−12c(c+2)+6[cA²−(c+2)B²].
```
Thus C=11 exactly when cA²−(c+2)B²=2c(c+2). Unlike the former singleton-1 rail, this conic has the polynomial point (c+2,c) for every c. The map
```
(A,B) ↦ ((c+1)A+(c+2)B, cA+(c+1)B)
```
preserves the form since (c+1)²−c(c+2)=1. The initial point and its first image both have coinciding offsets. Its second image is the displayed cubic pair. Substitution in 6(ΣT(m+w_i)−5T(m))=(3m²−1)S+3mQ+C gives 3mQ₀+12, as required.

For c≥2 all four nonsingleton offsets have magnitude >26. Their positives and negatives are distinct since A−B=4c²+8c+2>2c+2. The singleton 3 is unused in the compact three-run. The inequality m≥2A²−1952>A+c+2 ensures positivity. At c=1 the four extreme offsets are −32,34,−22,16, also distinct and absent from the triple, with m=977 and N=778098432. The center polynomial m is increasing and has leading term 64c⁶; N has positive leading term of degree 18. The distinct runs in this explicit family up through X therefore number Θ(X^(1/18)), not merely logarithmically many. This is a count of a family, not a density statement about all Pollock representations. The fourth radius is √m/2 + (1/2)m^(1/3) + O(m^(1/6)); the earlier Pell family has smaller excess, so this improves the count rather than that error term.

## Why two norm steps are needed on this polynomial rail

There are no nonnegative eventual polynomial radii of degree ≤2 producing distinct indices on this singleton-3, center-(c,−c−2) rail. For such a pair, if h=A−B then h is at most linear (the leading square terms of the conic force cancellation if either radius has degree two). Completing the square gives
```
(2B−ch)² = c(c+2)(h²−4).
```
If h is constant, polynomial squarehood at c=0 and c=−2 requires h=±2; the eventually nonnegative solution is the repeated-offset seed. If h is nonconstant linear, its square must equal 4 at both 0 and −2, with opposite h-values there. Thus h=±2(c+1). The eventually nonnegative solution is the first unit image (with a repeated offset); the other signs give negative polynomial radii. Hence the cubic degree is minimal for distinctness on this prescribed polynomial rail, not among unrelated charts.

## Exact replay

```js
const T=x=>(x*x*x-x)/6n;
const s=(v,k)=>v.reduce((z,x)=>z+x**BigInt(k),0n);
const triple=[[-26,-17,-1,19,25],[-24,-20,0,20,24],[-25,-19,1,17,26]].map(x=>x.map(BigInt));
let previous=0n;
for(let c=1n;c<=128n;c++){
 const A=(c+2n)*(4n*c*c+6n*c+1n), B=c*(4n*c*c+10n*c+5n);
 const w=[c-A,c+A,-c-2n-B,-c-2n+B,3n], m=s(w,2)-1952n;
 const N=5n*T(m)+976n*m, sets=[...triple,w];
 if(s(w,1)!==-1n||s(w,3)!==11n||new Set(sets.flat()).size!==20||N<=previous+4n)throw Error("state");
 for(let j=0;j<4;j++){
  const x=sets[j].map(v=>m+v);
  if(x.some(v=>v<2n)||x.reduce((a,v)=>a+T(v),0n)!==N+BigInt(j-1))throw Error("witness");
 }
 previous=N;
}
```

## Three historical draws

- [August Berggren fixed-cusp spine](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md): keeping the parameter explicit distinguishes the polynomial spine from an orbit with exceptional terms. Here c is free, though the unit acts inside its fiber.
- [August Keller fixed linear read](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-3535-fixed-keller-full-wreath-and-all-level-linear-primitivity.md): a compressed coordinate can sometimes retain the entire state. Our difference h determines the quadratic test but still needs an admissible square root; no monodromy claim transfers.
- [October machine clock and arithmetic orbit](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/root27_machine_bridges_20261026/atlas/README.md): distinguish the internal step from the scalar time read. Here two unit steps stay fixed while decoded m grows polynomially; neither is a Collatz orbit.
