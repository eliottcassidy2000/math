# One common start for many four-phase rails has a different primorial exponent

Let A be a fixed finite nonempty set of positive amplitudes (each coprime to 15). For each d in A use n vertices of the four-phase half-gap pattern g,g+d,g,g−d, with the same named initial phase and the same center g>max A, 15|g. Demand that the **union** of the offset sets omit a residue at every prime; equivalently one common starting phase is possible, not one phase per amplitude.

Define δ(A) as follows: on R/Z, minimize over u the length of the shortest closed arc containing 0 and all 1/2+d u for d in A. Then:

- If {0}∪2A fills F_p for some odd p, no joint realization exists for all sufficiently large n.
- Otherwise the least center satisfies log g_min(n;A) = (1/(3−4δ(A))+o(1)) n.

In particular, {1,4} costs exponent 2/5 instead of 1/3 for each separately; {1,4,16} costs 8/19 even though every pair separately costs at most 2/5. This is a genuine three-way shared-start cost, not an effect of changing an amplitude with n.

## Derivation from the one-amplitude autocorrelation

Use the [named four-phase autocorrelation chart](https://github.com/eliottcassidy2000/abstract-structures/commit/8dfb598f163a0bc7ea0d056f2d02a7b66f4c626e). First let n=4m. For an odd p≤n and g not divisible by p, the forbidden offsets for each d split after division by 8g into I,I+a,I+h_d,I+h_d+a, with I={0,...,m−1}, a=4^(-1), h_d=1/2+d/(4g). The complement C of I∪(I+a) is a circular interval of cardinality L=max(0,p−m−min(a,p−a)). The common allowed offsets form C intersected with all C+h_d. Thus the shifts 0,h_d must fit into a translate of an interval of L points.

The finite shifts divided by p are 0 and (p+1)/(2p)+d u, for u in (1/p)Z/Z nonzero. The discrete shortest covering span is (L−1)/p when L>0. The smallest finite span of the shifts is δ(A)+O_A(1/p): rounding a continuum minimizer changes every point by O_A(1/p), and in the other direction the additive displacement 1/(2p) changes an enclosing arc by at most 1/p. The continuum minimum is attained and δ(A)<1/2, by taking u just below 0; so a minimizer can be chosen away from 0. Also L/p=3/4−n/(4p)+O(1/p) whenever L>0. Consequently below p=n/(3−4δ(A))−O_A(1) no nonzero g can work (in the empty-interval case this is immediate). At g=0 the joint forbidden set is precisely {0}∪2A, independent of n once n≥4. This proves both the impossibility criterion and the primorial lower bound.

For the upper bound let α=1/(3−4δ(A)), and put all odd primes through αn+n/(log n)^2, including 3 and 5, in Q. Then log Q=(α+o(1))n. Write g=Qx. At each remaining prime p≤n, C is long enough that every u in one short interval around a continuum minimizer works: the move of each shift is at most (max A)|change in u|, while L/p−δ(A)≫_A 1/(log n)^2. Shrink slightly to an interval of permissible lattice points, avoiding zero. The permitted multiplier x mod p is therefore the inverse image of a single ordinary interval under x→1/(4Qx), with local density ≫_A (log n)^(-2). These are exactly the centered reciprocal masks used in the [four-phase short-interval CRT proof, §2](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md). Their product density is P^(-o(1)) where P is the product of remaining primes; the fixed-shift complete correlations use the same Weil bound because the coefficients 4Q are invertible. Thus for every fixed ε>0 a positive x≤P^ε works for n large. At p=2 choose an odd start, and p>n is no longer automatically harmless for a *union*. Address this by also considering n<p≤|A|n: C for p>n need not be a single interval; however the original two intervals are disjoint or overlap, and at u=0 the four lanes for any amplitude coincide, using only n points. The complement contains an interval of length at least (p−n)/4 by taking one of at most four gaps. For p>n+n/(log n)^2 choose u in a short nonzero interval around 0 of length ≫_A(log n)^(-2); all additional shifts relative to the zero-amplitude configuration move by at most (max A)|u|p, so a hole persists. Include the transition primes n<p≤n+n/(log n)^2 in Q as well, changing log Q by o(n). Above |A|n cardinality suffices. The same CRT argument handles the enlarged set of reciprocal masks (p/n remains bounded), delivering log g≤(α+O_A(ε)+o(1))n. Truncate or extend to lengths divisible by four to cover other n.

## Computing the circle invariant

For two amplitudes a,b divide by their gcd. If both reduced values are odd, take u=1/2 in the rescaled circle, and δ=0. Otherwise assume b>a. With representatives x,y in an interval containing zero, b x−a y=1/2 mod 1. An interval of span ℓ forces |b x−a y|≤bℓ, hence ℓ≥1/(2b). This is attained with y=0,x=1/(2b): choose u=(-1/2+k)/b and solve the resulting congruence in k using gcd(a,b)=1.

For any finite A the span equals one minus the largest circular gap among the shifts and 0. On any interval of u where their cyclic order is fixed, every gap is affine, so the largest gap achieves its maximum at a breakpoint. It is enough to test 0, the points with d u+1/2=0 mod 1, and the points with (d−d')u=0 mod 1. In particular {1,4,16} gives δ=5/32 at u=11/32 or 21/32. Its three pair minima are 1/8, 1/32 and 1/8. The shared g and one shared start cost more than any pair-equivalence model predicts.

## Exact computation

```js
function span(A){
 const test=[[0,1]];
 for(const a of A)for(let k=0;k<a;k++)test.push([2*k+1,2*a]);
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const d=A[j]-A[i];for(let k=0;k<d;k++)test.push([k,d]);
 }
 let best=[1,1];
 for(const [a,b] of test){
  const B=2*b,Z=[0,...A.map(d=>(b+2*d*a)%B),B].sort((a,b)=>a-b);
  const val=B-Math.max(...Z.slice(1).map((x,i)=>x-Z[i]));
  if(val*best[1]<best[0]*B)best=[val,B];
 }
 return best;
}
for(const [A,a,b] of [[[1,4],1,8],[[1,4,16],5,32],[[1,16],1,32],[[4,16],1,8]]){
 const [u,v]=span(A);if(u*b!==v*a)throw Error(A);
}
```

Archive draws: [positive-mass handoff audit](https://github.com/eliottcassidy2000/math/commit/a75b0a68457f213cceea09cb499c1fc5e9494e51), [fixed-mark two-apex suffix barriers](https://github.com/eliottcassidy2000/math/commit/2c8b357fc87400f8347388c092f33d75c0cd5342), and [Fischer-orthogonality exact checks](https://github.com/eliottcassidy2000/math/commit/551b1a30a60c0b41e763ec971f6b3e0fd47099ca). Everything here concerns admissible integer offsets. Dickson could give prime values at the union offsets; that would not make both different patterns simultaneously runs of consecutive primes.
