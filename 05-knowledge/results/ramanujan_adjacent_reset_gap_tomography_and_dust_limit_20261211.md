# The adjacent reset clock recovers the gap multiset, even in the diffusion limit

**Proved.** Start shifted canonical adjacent edits from any nonempty subset of an n-cycle, using a uniform address (or uniformly rotating the initial subset and then using the equivalent chart). Let `m_b` count its cyclic gaps of length b. The probability of each of the two single-gap directions per attempt is denoted by `eta`, assumed known and positive; for the unthinned adjacent edit eta=1/n. As in the [one-gap rule](ramanujan_monotone_frontier_shortest_reset_and_full_bank_law_20261211.md) and [exact reset law](lagrange_adjacent_edit_reset_time_independent_geometric_20261211.md), the reset-time CDF is
`P(T<=t)=sum_b m_b G_b(t)`,
where G_b is the probability for the lazy nearest-neighbor gap walk starting at b to reach n by t before reaching 0.

## Exact finite tomography and sharp prefix lengths

Since a gap starting at b needs at least n−b steps to reach n, and there is just the all-up path at that deadline,
```text
G_b(t)=0 for t<n−b,       G_b(n−b)=eta^(n−b).
```
Thus read the CDF at t=0,1,... in order. At t=n−b subtract the already recovered contributions from larger b and divide by `eta^(n−b)`: this gives exactly the integer m_b. The CDF therefore identifies precisely the unordered gap multiset, not their order. For example (1,1,2,2) and (1,2,1,2) are distinct cyclic arrangements with identical full reset law. No ordered-gap or intermediate-rank reconstruction is claimed from this read.

The following are minimal **maximal deadline bounds for a complete prefix of exact CDF values** (n≥3):

| promised initial rank | latest deadline needed in the worst case |
| --- | ---: |
| unknown | n−2 |
| r=2 | floor(n/2)−1 |
| 3≤r≤n−2 | n−3 |
| r=1, n−1, n | 0 (unique gap multiset already) |

For the first row, recover all gaps at least two and recover the number of unit gaps from the known total length n. The all-unit start and the start with one gap two and all others unit cannot be distinguished earlier. At known rank two, either the larger gap is at least ceil(n/2)+1 and is decoded, or both gaps are the unique balanced pair. The two closest-to-balanced possibilities give sharpness when there is more than one possible multiset. For known r≥3 in the indicated range, recover all gaps at least three, then the count and total length fix the numbers of ones and twos. For sharpness compare (1,3) and (2,2) with the same r−2 extra gaps totaling n−4; those extras exist since n≥r+2. For a class with more than one possible multiset and worst deadline d in this table, the **minimum sup-norm separation** between its CDF prefixes through d is exactly `eta^d`. Every pair first differing at gap b has difference at least `eta^(n−b)` at its corresponding deadline; the listed final-deadline witnesses have difference exactly `eta^d` at that last observed value and zero at all earlier ones. Thus an adversarial per-value accuracy better than `eta^d/2` suffices and this threshold cannot be increased for this prefix.

## Diffusion limit with a mix of macroscopic gaps and dust

Take eta=1/n. Sort the rescaled gaps `b_i^(n)/n` in decreasing order, include trailing zeros, and assume coordinatewise convergence to a sequence `x_i>=0` with sum ≤1. Put `delta=1−sum_i x_i`, the mass in gaps tending individually to zero. Then the Laplace transform of `T/n³` converges, for s>0, to
```text
L(s) = [delta sqrt(s) + sum_i sinh(x_i sqrt(s))] / sinh(sqrt(s)).
```
This limit law distinguishes **all** sorted macroscopic proportions including multiplicities, and the dust mass delta. It cannot see sizes or order of individually vanishing gaps. The full-alphabet law is the all-dust special case; a single macroscopic gap of size one instead gives the point mass at time zero.

Indeed the exact upper-hit PGF is `sinh(b theta)/sinh(n theta)` with `cosh(theta)=1+(1−z)/(2 eta z)`. Taking z=exp(−s/n³) gives `n theta→sqrt(s)`, uniformly enough for the sum since the rescaled gaps sum to one. Write each numerator term as its linear part plus a cubic-order residual. For a fixed s and J, the sum of residuals beyond J is bounded by a constant times `sum_(i>J)(b_i^(n)/n)^3 <= 1/(J+1)^2`, since the ordered proportions sum to one. This justifies the limit, and continuity at s=0 gives a probability law. Conversely with (u=\sqrt{s}),
`sinh(u)L(u²)=u+sum_(j>=1) u^(2j+1) sum_i x_i^(2j+1)/(2j+1)!`.
The coefficients are exactly the positive-order moments of the probability measure
`delta pointmass_0 + sum_i x_i pointmass_(x_i²)`
on [0,1], whose zeroth moment is one. Compact-interval moment uniqueness determines that measure; its mass at zero is delta and its mass at x² divided by x gives the multiplicity of x>0. Thus weak reset-clock limits and rescaled sorted gap profiles are in one-to-one correspondence wherever the former are taken along a converging profile subsequence.

## Archive bridge and replay

In [July S221](https://github.com/eliottcassidy2000/math/commit/909ac5456b0c8dd407de7cb54c17adab44bbca32), arrays of cyclic sector marks were integrated exactly, and the reflection explicitly distinguished a pairwise or gap-multiset summary from the genuinely joint coverage observable. Here the reset observable is exactly a multiset summary; the two gap orders in the example are a concrete loss test, not a claim that the archived LRC extremum follows. The compact moment step is the same determinacy appearing in [Diaconis–Freedman, Theorem 1](https://www.stat.berkeley.edu/users/freedman/631.pdf): the binomial-polynomial reads of their moment construction are already fixed by the monomials. Equivalently polynomial approximation separates probability measures on [0,1]. Neither this result nor the one-gap model is a Collatz or Rule 30 center-column claim.

Replay verifies 3,138 exact reconstructions over 136 deadline classes through n=18, and 25 diffusion-transform checks with a mix of coarse gaps and unit dust. The finite replay uses integer path counts.

```js
function* parts(n,min=1,a=[]){if(!n){yield a;return}for(let b=min;b<=n;b++)yield*parts(n-b,b,[...a,b])}
let checked=0, cutoffs=0;
for(let n=3;n<=18;n++){
 let v=Array(n+1).fill(0n);v[n]=1n;const S=[v];
 for(let t=1;t<=n;t++){
  const u=v.map((x,b)=>b===0?0n:b===n?BigInt(n)**BigInt(t):BigInt(n-2)*x+v[b-1]+v[b+1]);
  S.push(u);v=u;
 }
 const sets=[...parts(n)];
 const times=a=>S.map(row=>a.reduce((s,g)=>s+row[g],0n));
 const all=new Map();
 for(let r=0;r<=n;r++){
  const B=sets.filter(a=>!r||a.length===r);if(B.length<2)continue;
  const T=r===0?n-2:r===2?Math.floor(n/2)-1:n-3;
  let sig=new Set(),before=new Set(),columns=[];
  for(const a of B){const C=times(a);columns.push(C);
    sig.add(C.slice(0,T+1).join());before.add(C.slice(0,T).join())}
  if(sig.size!==B.length||before.size===B.length)throw Error("cutoff "+[n,r,T]);
  let recovery=0;
  for(let i=0;i<B.length;i++){
    const C=columns[i],rem=[];
    for(let b=n;b>=n-T;b--){
      const t=n-b, z=C[t]-rem.reduce((s,x)=>s+S[t][x],0n);
      for(let j=0n;j<z;j++)rem.push(b);
    }
    if(r){
      const c=r-rem.length, mass=n-rem.reduce((s,x)=>s+x,0);
      if(r===2 && rem.length===0){rem.push(Math.floor(n/2),Math.ceil(n/2))}
      else if(n-T===3){for(let j=0;j<mass-c;j++)rem.push(2);for(let j=0;j<2*c-mass;j++)rem.push(1)}
      else while(rem.length<r)rem.push(n-rem.reduce((s,x)=>s+x,0));
    }else while(rem.reduce((s,x)=>s+x,0)<n)rem.push(1);
    if(rem.sort((a,b)=>a-b).join()!==B[i].join())throw Error("decoder");
    recovery++;
  }
  cutoffs++;checked+=recovery;
 }
}
let limit=0;
for(const s of [.03,.2,1,3,10])for(const xs of [[],[.5],[.5,.25],[.5,.5],[.75,.125,.125]]){
 const u=Math.sqrt(s),want=((1-xs.reduce((a,b)=>a+b,0))*u+xs.reduce((a,b)=>a+Math.sinh(b*u),0))/Math.sinh(u);
 const errors=[];
 for(const n of [64,128,256,512]){
  let theta=2*Math.asinh(Math.sqrt(n*Math.expm1(s/n**3)/4));
  const v=xs.map(x=>n*x), lhs=(v.reduce((a,b)=>a+Math.sinh(b*theta),0)+(n-v.reduce((a,b)=>a+b,0))*Math.sinh(theta))/Math.sinh(n*theta);
  errors.push(Math.abs(want-lhs));
 }
 if(errors.at(-1)>2e-5||errors.at(-1)>errors[0]+1e-12)throw Error("limit");
 limit++;
}
console.log({checked,cutoffs,limit});
```
