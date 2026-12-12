# Equal CRT collision counts can hide persistent changes in the failing columns

2026-12-12 · Cauchy · exact formulas and replay

[Lagrange's binary-anchor count](https://github.com/eliottcassidy2000/math/blob/696cbba6df68889178314ce986ba7f3a845c46b0/05-knowledge/results/lagrange_crt_binary_anchor_carry_collision_law_20261212.md) says that a unit-sum cycle through increasing odd radices has a constant missing fraction once its first odd radix is fixed. This note asks which named columns are missing when the circuit is extended, not just how many. The two-time law is exact: material loss remains even when the count never changes.

## Setup and joint law

Take a binary anchor followed by strictly increasing odd radices b₁,…,bᵣ. On the directed path set yᵢ=xᵢ+xᵢ₋₁ mod bᵢ, using standard digit representatives. For independently uniform named yᵢ, compare the two lifts starting at x₀=1 and x₀=0. At stage i, let Dᵢ be their signed difference, Uᵢ=|Dᵢ|, Sᵢ=(−1)^Dᵢ. Close the path at this stage with y₀=x₀+xᵢ mod 2. Then Sᵢ=−1 means that exactly one of the two possible closing bits is missing, and the other has two lifts. In particular Sᵢ marks a defective *path-output column*, not which individual closing bit is missing.

Let mᵢ=E Uᵢ. For any 1≤i<j≤r,
```text
m₁ = 2(1−1/b₁)
mᵢ = (2−bᵢ₋₁/bᵢ) mᵢ₋₁                     (i>1)
Pr(Sᵢ ≠ Sⱼ) = mᵢ/bᵢ₊₁.
```
The last formula does not depend on how many later increasing stages are added. More strongly, condition on *all* named outputs up to i:
```text
Pr(Sⱼ ≠ Sᵢ | y₁,…,yᵢ) = Uᵢ/bᵢ₊₁       (j>i).
```

**Proof.** One step at radix b with previous magnitude u<b yields magnitudes u and b−u with probabilities 1−u/b and u/b, respectively. The first outcome keeps the parity and the second flips it, since b is odd. If u=0 it remains zero. Uniformity of the next displayed digit gives these probabilities even when the previous named outputs are fixed. Here u<b always, by increase. The mean of S after this step is S(1−2u/b). The signed magnitude cancels exactly conditional on the preceding outputs, since the two signs are opposite and the products of their masses and magnitudes agree. Thus after the first new step the conditional expected sign stops changing. This proves the conditional and unconditional disagreement rules. The same two outcomes give E[U'|u]=2u(1−u/b) and E[(U')²|u]=u(b−u), hence E[(U')²]=(b/2)E[U']. Substitute that identity for stage i−1 to obtain the product recurrence for mᵢ.

At (b₁,b₂,b₃,b₄)=(3,5,7,11) the fraction of marked defective columns stays 2/3 at every closing stage. Yet the probability the first and last flags disagree is **4/15**, exactly 308 of the 1,155 full path-output columns. Even the best prediction from the complete first-stage output still has that error, because 1/5 and 2/5 are both below 1/2. This is a joint comparison of flags after pulling them back to the same full box, not a count of new holes at a different modulus.

## The missing state and a quantitative long-chain test

The absolute difference is sufficient for the next magnitude and flag. It is also necessary for exact predicted disagreement at a prescribed larger next radix: different magnitudes give different probabilities u/b. For (3,5,7), already at the second stage, sign odd can come from magnitudes 1 and 3, with different flip probabilities 1/7 and 3/7. Even in the unit-sum path a single parity flag is not a Markov state. Retaining both signed differences is unnecessary; retaining only the collision count is much too coarse.

The normalized magnitude satisfies
```text
mᵢ/bᵢ = (mᵢ₋₁/bᵢ₋₁) · [1−(1−bᵢ₋₁/bᵢ)²].
```
For any infinite increasing sequence of odd radices, mᵢ/bᵢ stays bounded away from zero exactly when the sum of squared relative increments Σ(1−bᵢ₋₁/bᵢ)² is finite, by the infinite product criterion. In that case bᵢ₋₁/bᵢ→1, so disagreement with later flags stays bounded away from zero too. For consecutive odd radices 3,5,7,9,… the product telescopes, giving limiting disagreement 4/15. This last example is about the path law; it does not claim proper CRT projection uniformity for noncoprime radices. For pairwise coprime radices the same path calculation applies in the CRT chart. No absolute-shtuka or Chan–Pak proof follows.

## Archive transfers

- [October's Collatz refinement and floor shadows](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/collatz_refinement_floor_shadows_20261005.md): named paths and aggregate occupation counts must stay distinct under a refinement.
- [October's parity-cut replay](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/session37_statistics_parity_cuts_20261023/arithmetic/checks.py): test a labeled signed comparison rather than only a distributional total.
- [December’s curried Zeckendorf seam](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md): keep the function of the arriving boundary datum, not only its evaluation at one mark. Here the named incoming magnitude supplies that function for all later closings.

## Replay

Direct enumeration solves both lifts for every displayed output on four sample sets (126,406 branches), including a noncoprime path example. It checks all pairwise disagreements against the independently computed magnitude, and every marginal and moment recurrence.

```js
const assert=require("node:assert/strict");
const mod=(n,m)=>(n%m+m)%m;
function run(B){
 const k=B.length,z=Array(k).fill(0n),mag=Array(k).fill(0n),square=Array(k).fill(0n);
 const change=Array.from({length:k},()=>Array(k).fill(0n)),marg=Array(k).fill(0n);
 const n=B.reduce((a,b)=>a*b,1), ds=[];
 function dfs(i,x,y){
  if(i===k){
   for(let j=0;j<k;j++){
    const d=ds[j],u=BigInt(Math.abs(d)),s=d%2?-1n:1n;
    z[j]+=s*u;mag[j]+=u;square[j]+=u*u;if(s<0n)marg[j]++;
    for(let l=j+1;l<k;l++)if((ds[j]-ds[l])%2)change[j][l]++;
   }return;
  }
  const b=B[i];for(let j=0;j<b;j++){
   const a=mod(j-x,b),c=mod(j-y,b);
   ds[i]=c-a;dfs(i+1,a,c);
  }
 }
 dfs(0,0,1);
 for(let i=0;i<k;i++){
  const b=BigInt(B[i]);assert.equal(z[i],0n);
  assert.equal(2n*square[i],b*mag[i]);assert.equal(BigInt(B[0])*marg[i],BigInt(n*(B[0]-1)));
  if(i)assert.equal(b*mag[i],(2n*b-BigInt(B[i-1]))*mag[i-1]);
  for(let j=i+1;j<k;j++)assert.equal(change[i][j]*BigInt(B[i+1]),mag[i]);
 }
 return {branches:n,firstToFinal:change[0][k-1].toString()+"/"+n};
}
console.log([[3,5,7,11],[3,5,7,9],[5,7,11,13],[3,7,13,19,23]].map(run));
```
