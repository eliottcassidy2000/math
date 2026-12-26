# Arbitrary-height fork excursions: sharp return law and a no-finite-clock quotient

2026-12-26. Let T(x)=(3x+1)/2 for odd x and x/2 otherwise. For a common dyadic input state y=3^j x+b, with j integer and b in Z[1/3], x Haar-uniform on Z2. The difference of cumulative odd counts is j (when initially zero). We study return to j=0, not necessarily equality of offsets. The [exact displacement autocorrelation](https://github.com/eliottcassidy2000/each-problem/commit/c734e146020302ff8233c9d9fb9841e3a3adb275) independently verifies that true synchronization requires the slope and offset to vanish together.

## 1. Uniform law from every initial slope height

Swap legs if needed, so initial slope exponent h=|j|≥1. Uniformly over all entering admissible b, if L is the physical shortcut time to the first visit j=0, then for all integers n≥1

    P(L>n) ≍ min(1,h/sqrt(n)).

Consequently for 0<α<1/2, E L^α ≍_α h^(2α); every moment α≥1/2 diverges. For Laplace s>0, 1-E exp(-sL) ≍ min(1,h sqrt(s)). All constants independent of b and h. These are laws of one *count-clock* excursion, not of the true synchronization deadline.

Proof. Each parity of x is fair conditional on the preceding dyadic cylinder, and the updated x is again Haar-uniform. Since 3^j is a dyadic unit, the two parities differ exactly when b is odd. At a fork, the direction of j is a fair coin conditional on the entire past, including the common run preceding the fork. For a fixed nonzero j, t common steps are equivalent to (3^j−1)x≡−b mod2^t by the bijective parity coding. Write a(j)=v2(3^j−1) (for negative j use the same valuation as positive |j|). If v2(b)<a(j), the common run lasts exactly v2(b); otherwise its length is a(j)+a geometric fair-bit tail of mean 1. Thus the next fork is a.s. finite and the conditional expected cost of a visit at height j, including the fork step, is ≤a(j)+2. LTE gives a(j)=1 for j odd and 2+v2(j) for j even.

The embedded slope walk before zero is therefore ordinary symmetric random walk from h. Let τ0 be its hit time of zero; L≥τ0. Reflection gives exactly

    P_h(τ0>n)=sum_{r=1-h}^h P_0(S_n=r)

for S_n the unconstrained symmetric walk. The central binomial local estimates (or Stirling) give this quantity comparable to min(1,h/sqrt(n)), uniformly in parity, h and n. This proves the lower bound.

For upper bound assume h<sqrt(n), set H=ceil(sqrt(n))+1. Stop the embedded walk at 0 or H. The escape probability is h/H, and its Green function is G_h(j)=2 min(h,j)(H−max(h,j))/H for 1≤j<H. This formula follows from the piecewise-linear discrete Poisson equation with a unit source and zero boundary. In particular G_h(j)≤2h. The expected physical duration up to this stopping event is

    ≤sum_{j=1}^{H-1} G_h(j)(a(j)+2)
    ≤2h sum_{j<H}(4+v2(j)) ≤10hH,

since sum_{j<H} v2(j) = sum_{r≥1} floor((H−1)/2^r) < H. Conditional waiting costs are bounded at each visit; no independence of waiting times is assumed. Hence P(L>n)≤h/H+10hH/n=O(h/sqrt n). When h≥sqrt n the trivial upper bound suffices. This also proves almost-sure return. Integrating the tail gives the fractional moment assertions and, via 1-E exp(-sL)=s∫exp(-st)P(L>t)dt, the stated Laplace comparison.

## 2. Positive literal displacements and synchronization lower tail

At zero slope with integer displacement d≠0, the first fork has exactly v2(d) common bits before it. After it the slope height is one. So for any nonzero d the time R to the first *departed* count tie satisfies

    P(R>v2(d)+1+n) ≍ n^(-1/2), n≥1,

uniformly over d. The actual synchronization time is ≥R, since equality together with count tie cannot occur while the count difference is nonzero or before the first fork (the affine map is injective on common branches). It follows that a uniform o(n^(-1/2)) upper tail for true synchronization is impossible: even if eventual synchronization were certain, its mean deadline would be infinite. This is a Haar/dyadic-residue ensemble result for fixed displacement; it is not the claim that an individual positive pair has infinite stopping time.

## 3. A finite height quotient cannot keep the full absorption-time law

Consider states j=0,b=2^t for t≥0. The first t transitions are common, and b evolves by ×1/2 or ×3/2, never zero. At the end of the t steps it is positive odd. By the exact two-step exclusion in the displacement autocorrelation theorem, at least three further steps are necessary for simultaneous equality and counts. Conversely choose the first t parities all zero, reducing to d=1, then x=4 mod8 gives parity words 001 and 100 for x and x+1 (both have count one and meet at step 3). Therefore the first possible absorption time from (0,2^t) is exactly t+3; this time has strictly positive probability on a dyadic cylinder.

Every one of these states is distinguished by its absorption-time law. In particular no finite-state quotient (even one retaining j exactly at these states) can retain all finite-deadline absorption probabilities. A height-weighted infinite-state potential can still bound absorption or provide an approximation. This obstruction only rules out a finite exact clock, not useful finite bounds.

## 4. Independent finite residue check

For d=1,2,3,4,7,8,27 and all 2^14 positive canonical representatives of dyadic residues, run both shortcut orbits for 14 steps, record first departed count tie and first synchronization (if any). This gives 1,605,632 pair-step checks; no earlier synchronization than the count return. At deadline 14, first-return survival counts respectively 4784,5211,5228,5525,4786,5752,4763; actual synchronization survival counts 10254,12466,14403,13914,15288,14889,16020. Both columns refer to the same 16384 input residues per d, not an independent parity model.

```js
let N=1<<14,checks=0;const T=x=>x%2?(3*x+1)/2:x/2;
for(let d of [1,2,3,4,7,8,27]){
 let tails=0,abs=0;
 for(let a=0;a<N;a++){
  let x=a+N,y=x+d,delta=0,depart=false,R=Infinity,A=Infinity;
  for(let n=1;n<=14;n++){
   delta+=(y%2)-(x%2);x=T(x);y=T(y);
   if(delta!==0)depart=true;
   if(depart&&delta===0&&R===Infinity)R=n;
   if(delta===0&&x===y&&A===Infinity)A=n;checks++;
  }
  if(A<R)throw Error("early");tails+=R>14;abs+=A>14;
 }
 console.log(d,tails,abs)
}
console.log(checks)
```

The [September excursion forest](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_posets_dags_20260927_spine_descent_tree.md) separates completed height excursions from actual descent. The [marked pair renewal law](https://github.com/eliottcassidy2000/each-problem/commit/8c46643c235a710d0152111a7dd7d69a476e0e84) measures returns in its own fair clock; the present valuation-weighted transfer establishes their physical duration for all entering slope heights. The [physical inverse frontier duration](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531) likewise keeps actual elapsed time, using a different measure and strict branching rather than recurrence. The distribution of the offset at the next count tie remains the missing synchronization gate.