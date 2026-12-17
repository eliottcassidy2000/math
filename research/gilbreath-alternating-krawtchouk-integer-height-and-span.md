# Exact integer cost of a decreasing Krawtchouk chamber

The [simultaneous alternating-row construction](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) uses a rational half-line and clears denominators on finite windows. The denominators are not just a feature of that witness. The same sign chamber cannot occur on an integer half-line, and its exact finite cost can be computed. This concerns the **named signs** in that construction, not all tapes with the same final stencil. In particular the [dyadic single-window dilation](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md) need not use the same chamber.

Let the input have n=r+L sites, r≥2 and L≥1. Write Δ for the forward difference and D=−Δ. Require all signed comparisons before fold r to be positive, fold r to have alternating signed comparisons, and every comparison after r to be negative through the apex. Let g be the positive length-L row just after fold r.

**Exact minimum at fold r.** Every such integer chamber satisfies g_i≥2^(L−1−i). Equality simultaneously at all sites is possible. More generally, the minimum of g_0 if only the first k comparison rows after r must be negative (0≤k<L) is Σ_(s=0)^k binom(L−1,s). Indeed D^s g>0 for s=0,...,k. Set h_s=D^s g; every row h_s is obtained from its rightmost value by summing h_(s+1) backwards. Every right-edge value is a positive integer, and every entry of h_k is a positive integer. Replacing those free data by 1 makes every h_s entry componentwise minimal. The backwards sums give g_i=Σ_(s=0)^k binom(L−1−i,s); at k=L−1 this is the geometric row. The alternating row can be integrated back to a strictly positive earlier row by choosing the phase and the initial value below, and every earlier fold by positive differences.

**Exact input span for the full chamber.** Let g_i=2^(L−1−i), set s_j=Σ_(i<j)(−1)^i g_i, and set u_j^+=1+s_j or u_j^−=1+g_0−s_j for 0≤j≤L. Here u is the positive row before fold r. The minimum span is the lesser of the following two integers:
```
B_± = Σ_(k=1)^(r−2) binom(n−1,k)
      + Σ_(j=0)^L binom(n−2−j,r−2) u_j^± .
```
For a positive-decreasing g, the minimum of the alternating partial sums is 0 at j=0 and the maximum is g_0 at j=1. Therefore those two formulas for u use the least allowable initial value in each phase. Moreover each component is 1 plus a nonnegative sum of some individual g_i and adjacent drops g_i−g_(i+1): group terms from the left for u^+, and use g_0−s_j and group starting at g_1 for u^−. Both g and Dg are componentwise minimized by the same backwards-sum data (when L=1 the latter row is empty). Then integrate (r−1) times, taking each lower positive first entry equal to 1 and x_0=0. The standard binomial summation formula yields B_±; all coefficients are nonnegative. This proves optimality for each phase, and the construction gives equality. At (r,L)=(3,4), the phases cost 82 and 80; at (4,4) they cost 190 and 216, so choosing a phase uniformly across parameters is not justified.

**Half-line and prime-gap consequences.** No infinite nonnegative integer row can have strict alternating comparisons immediately followed by a whole strict monotone absolute-difference row. If the absolute magnitudes decrease, nonnegative integers cannot do so forever. If they increase, group each positive jump with the subsequent negative jump (starting at either index 0 or 1 according to phase). Every pair reduces that parity subsequence of the preceding row by at least 1, again impossible. This argument does not need the earlier folds. Also, after the first fold, the maximum of a nonnegative difference row cannot increase under an absolute fold. Therefore on an actual consecutive block of odd primes with largest gap H, divide differences by 2; for this specific chamber one must have 2^(L−1)≤H/2. If a Cramér-scale gap cap holds, it limits L to 2 log₂ log X+O(1) locally.  Crucially, g_0 reads only the first r+1 primes, so the gap of size at least 2^L must occur among the **first r gaps**, not anywhere in the L-step window. For fixed r and starts p∈[X,2X], these gaps all lie below 4X for sufficiently large X by the prime number theorem. Since the disjoint gaps there have total length O(X), at most O(rX/2^L) starts can meet the condition, and the proportion is O(r log X/2^L). In particular L≥(1+ε)log₂ log X is excluded at density one for each fixed r. The [run-length estimate with only the first decreasing row prescribed](https://github.com/eliottcassidy2000/math/blob/5f6de60f13926648471aca5bdcb8b08b59f66f86/research/littlewood-gilbreath-alternating-chamber-prime-run-length.md) has weaker hypotheses and gives polynomial rather than exponential height; the two estimates concern different sign promises.

This is a transfer **from** a gap cap to this chamber, not a gap bound or a theorem about the prime-2 wall.

Archive moves: [integer boundary cost versus a succinct product](https://github.com/eliottcassidy2000/math/blob/ee7a2d35593a78aa7287114a9d253a8e689e98a0/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md) motivates pricing the realization rather than its stencil; [dyadic wall multiplicities](https://github.com/eliottcassidy2000/math/blob/845f3df25ac0addf90c4b5b9edf8d652f9ea7a6d/research/gilbreath-dyadic-lucas-wall-closed-cooling-formulas.md) distinguish changing a boundary mark from changing a Pascal support; [central Pascal read dichotomy](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md) separates exact visibility from the cost of an integer input.

## Replay
This generates both optimal phase candidates, directly folds each one, and checks its signs at every cell for r=2,...,9 and L=1,...,18 (288 tapes). The proof above supplies the lower bound.

```js
const replay=()=>{
let rows=[];
for(let r=2;r<=9;r++)for(let L=1;L<=18;L++){
 const g=Array.from({length:L},(_,i)=>2n**BigInt(L-1-i));
 let best=null,phases=[];
 for(const s of [1n,-1n]){
   const u=[s===1n?1n:1n+g[0]];g.forEach((z,i)=>u.push(u.at(-1)+s*(i%2?-1n:1n)*z));
   let x=u;
   for(let k=r-2;k>=0;k--){let a=[k?1n:0n];x.forEach(v=>a.push(a.at(-1)+v));x=a;}
   const span=x.at(-1);
   for(let k=1;k<=r+L-1;k++){
     const d=x.slice(1).map((v,i)=>v-x[i]);
     if(!d.every((v,i)=>k<r?v>0n:k===r?v===s*(i%2?-1n:1n)*g[i]:v<0n))throw [r,L,k,s];
     x=d.map(v=>v<0n?-v:v);
   }
   phases.push(Number(span));best=best===null||span<best?span:best;
 }
 if(r<=4&&L<=6) rows.push([r,L,...phases,Number(best)]);
}
return rows;
};
const a=replay();
if (String(a[a.findIndex(x=>x[0]===3&&x[1]===4)])!=="3,4,82,80,80") throw Error("span check");
```
