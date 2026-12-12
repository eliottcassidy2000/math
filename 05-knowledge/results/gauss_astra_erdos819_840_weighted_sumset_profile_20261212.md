# A weighted target-window transfer from the Astra sumset construction

2026-12-12 · Math seminar. **Status:** proved conditional on the specific published written placement and lifting lemmas of the cited project, used here as mathematical inputs, not independently re-audited or formalized. We prove the localization and weighted optimization below. No originality or settled status is claimed for the inputs beyond their source records.

Source: [Cinna Davis and the Astra/Codex project](https://itsdavis.com/solved-conjectures/), in particular its [whole sumset curve](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/curve.md), [random placement](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/packing.md), and [digit lifting](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/lifting.md) for [Erdős 819](https://www.erdosproblems.com/819), [840](https://www.erdosproblems.com/840), and [Pikhurko's Problem 11](https://pikhurko.github.io/E/Pikhurko06dm.pdf#page=9). The source’s [sharp-asymptotics status page](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/README.md) explicitly calls this a written proof candidate. It supplies an author audit and finite checks, not Lean or independent review.

## Result

Let k/√N→c>0. For any bounded nonnegative Riemann-integrable weight w on [0,2], including an indicator of several disjoint target intervals,
```
lim (1/N) max_{|A|=k, A⊂[1,N]} Σ_{s∈A+A} w(s/N)
  = sup_{ρ} ∫₀² w(x) min(1,(c²/2)(ρ*ρ)(x)) dx .
```
The supremum is over all probability densities on [0,1]. More sharply, for **each fixed** ρ there are sets A_N of the required size whose sum-profile measures have every subsequential weak limit at least min(1,(c²/2)(ρ*ρ)) dx as measures. Thus the same construction can be tested against every nonnegative continuous window, not one window picked after the fact. It does not assert that there are no extra sums.

This is more than redistributing a known total. For N=7 and k=4, the total maximum is 10 distinct sums, but no total maximizer covers all six targets 6,7,8,9,10,11. The set {1,3,5,6} covers all six.

## Upper bound: interpolate the *capped* density

Use precisely the source's intervals of mass 1/k around the shifted points a−1. The scaled convolution k²(ρ_N*ρ_N)/(2N) linearly interpolates r_s/2 at (s+1)/N, where r_s counts ordered representations of s after shifting. Capping at one is concave, so the result dominates the interpolant with node values min(1,r_s/2). For continuous w, weighing hat functions replaces the exact integral by the weighted node sum divided by N with error at most 2ω_w(1/N), using the modulus of continuity. At most k diagonal-only nodes cost half a unit; undoing the shift of sum coordinates costs O(ω_w(1/N)). Therefore the weighted sum divided by N is bounded above by the displayed supremum at k/√N up to o(1). Varying c has Lipschitz error at most ‖w‖∞ |c²−c'²|/2, since ρ*ρ integrates to one.

## Lower bound: repair all sum buckets before choosing a test

Work first with a step density on L intervals, as in the source. Put M=LQ for its finite board. For each possible mark sum s, the source placement has a conditional mean μ_s=e₀(ρ*ρ)((s+1)/M)/M and variance O(t³), uniformly in s. Write Z_s for its actual count. Summing the positive deficits relative to the ideal capped counts gives
```
Σ_s [min(g,μ_s)−min(g,Z_s)]₊ ≤ Σ_s |Z_s−μ_s| .
```
Expectations on the right sum to O(M t^(3/2)) by Cauchy–Schwarz. Add the source's common-bucket and boundary deletion losses, nonnegative and bounded in expectation in total. Consequently one choice of placement and deletions has **total positive bucket deficit** o(Mg) in the source order of limits: choose t and the bucket width large, then Q large. This is one choice for all weights, not a separate choice for each window. Here g≈t²/(Lc²), so the first normalized loss is O(t^(−1/2)) for fixed L,c; e₀/(Mg) tends to c²/2 in that same order of limits.

Now lift. Each retained edge at mark sum s supplies F² distinct integer sums, all in [sP,(s+2)P). With N fitted to MP as in the source, these sums differ in normalized location from (s+1)/M by at most 1/M+o_N(1). The same F² applies to each retained edge, and all the retained sums are distinct even across different marks. From the source size relation F²/N=(1+o_N(1))/(Mg), every nonnegative continuous test w therefore has lower limit at least the Riemann sum for the displayed capped target profile. The aggregate error is bounded by ‖w‖∞ times the total positive bucket deficit plus O(ω_w(1/M)); unmarked sums can only help. Removing o(√N) excess vertices discards o(N) sums, hence incurs o(1) error uniformly for bounded weights. Adding unused vertices is harmless.

Approximate any probability density by step averages in L¹. Young's elementary inequality gives ‖ρ*ρ−σ*σ‖₁≤2‖ρ−σ‖₁, so the capped target profiles converge in L¹ too. Diagonalize the placement and lift with errors tending to zero, independently of the test; the modulus bound proves the stated weak domination. Finally extend the optimization identity to bounded Riemann-integrable w by step brackets on fixed intervals: the continuum densities are capped by one, and the discrete distinct-sum measures put at most |J|+O(1/N) on each fixed interval J. Darboux gaps can therefore be made arbitrarily small. Unlike an arbitrary measurable weight sampled on a rational lattice, Riemann-integrable tests have this guarantee.

## Scope and replay

The upstream placement estimates and modular lifting are dependencies. The new obligation is simultaneous bucket-level control and localization through the carry, rather than the previously published total. The replay checks the loss inequality, the localization through two digit blocks, and the small counterexample to using a total maximizer. Finite checks do not establish the variational limit.

```js
const ok=x=>{if(!x)throw Error("test failed")};
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
let M=0,T=0;
for(let m=0;m<128;m++)if(pop(m)===4){
 const A=Array.from({length:7},(_,i)=>i+1).filter((_,i)=>m>>i&1), S=new Set;
 for(const a of A)for(const b of A)S.add(a+b);
 const W=[...S].filter(s=>s>=6&&s<=11).length;
 if(S.size>M){M=S.size;T=0} if(S.size===M)T=Math.max(T,W);
}
ok(M===10&&T===5);
const B=[1,3,5,6],S=new Set;for(const a of B)for(const b of B)S.add(a+b);
ok([6,7,8,9,10,11].every(x=>S.has(x)));
let cap=0,carry=0;
for(let g=1;g<=20;g++)for(let z=0;z<=32;z++)for(let u=0;u<=32;u++){
 ok(Math.max(0,Math.min(g,u)-Math.min(g,z))<=Math.abs(u-z));cap++;
}
for(let p=1;p<=24;p++)for(let x=0;x<p;x++)for(let y=0;y<p;y++)
 for(let s=0;s<=10;s++){
  const S=s*p+x+y;ok(S>=s*p&&S<(s+2)*p);carry++;
 }
console.log({cap,carry,finiteWindow:6,unweightedWinnerWindow:T});
```
