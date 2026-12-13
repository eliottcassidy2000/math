# The marked cap-three wall has an exact three-event first-failure test

Start from [the archived four-vertex Walsh square](https://github.com/eliottcassidy2000/math/blob/b1bcb365843af6d029680d287f1bc022c08ec09a/07-reflections/tetrahedral-k4-haar-xor-cycle-bridge-codex-20260816.md), [Parmenides's marked cap-two reset](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md), [Kaczynski's cap-three ledger](https://github.com/eliottcassidy2000/math/commit/69272d5715a0c92eb8736e2c361fe0e4206fc2ca), and [Fermat's uncapped odd-base test](https://github.com/eliottcassidy2000/math/commit/85e0eda73fe1d28e59ac64f439b60200f9cea716). Under a fixed cap-three strip these yield a stronger, entirely local stopping criterion. No late XOR cancellation has to be estimated.

Let X_i(t+1)=|X_i(t)−X_(i+1)(t)| for i<r, with r≥1, and suppose columns 0,…,r have heights in {0,1,2,3}. The right trace X_r(t) may be prescribed externally. Restart at t₀ with X_0(t₀)=1. Write heights as p+2H. The parity row is Pascal. The high read uses one marked K4 per pair: in the transitive chart O,L,R,A switch the cut marked (0,H_L,H_R,0). O–L and O–R retain the high bits; L–R reads their XOR. If parent parities agree, read L–R. If they differ, read L–R AND the anchor bit of the **odd** parent; this retains exactly the state in which the odd parent is 3 and the even parent is 0. In unrooted K4 it is not possible to make these distinct reads. This is the actual marked switch, not just a label on a calculation performed elsewhere.

## Three possible first alarms

For each wall parity-zero block [a,b), set L=b−a; unbounded b is allowed.

1. **Opening reset.** Among j=0,…,min(r,L)−1 test the adjacent pair X_j(a−1), X_(j+1)(a−1). These pairs are odd. The earliest unequal pair at j is a candidate at time a+j.
2. **Even contact.** If X_r(s)=2 and all cells X_0(s),…,X_r(s) are even, flag time s+r.
3. **Maximal contact.** If X_r(s)=3 and X_0(s),…,X_(r−1)(s) are all *zero as integers*, flag time s+r.

The earliest of these candidates is exactly the first time the left cell exceeds one. For a finite observation window, only count candidates that fall within it, truncating an open block at the right end. The statement uses actual right traces and row marks, not a hypothetical reconstruction from parity alone.

## Why no later interior injection matters

Within a wall zero block, at time s the leading b−s cells of the full parity row are zero: a first one moves left one site per row. In a finite strip use this only through column r; it follows by the same triangular dependence, or by extending any prescribed boundary parity trace to an ordinary Pascal array. The leading min(r,L)+1 cells of the preceding row a−1 are all odd (within the strip): their adjacent XORs are zero, and the leftmost bit equals one.

Any same-block interior XOR injection that can still affect the wall has j<b−s at its birth (j,s), since it needs at least j steps to reach the wall. For s>a, its parents lie in the preceding leading even prefix of length b−s+1. They are both even, so an odd-pair injection is impossible there. Thus the whole interior forcing in the earlier general ledger **collapses to the opening row a**.

For the first r ticks from a, the wall reads the triangular Pascal transform of the opening high bits, which are the adjacent XORs of the odd-base highs. The newest bit always has coefficient one. Hence the first unequal opening pair produces the first early even failure. If that prefix is clean, no boundary contact can reach the wall before a+r. After that, an eligible height-2 contact reaches at age r with one route, so the earliest has no other contribution to cancel it. The condition that the first r+1 cells at s are all even is precisely s+r<b in that zero block. Earlier contacts which fail the condition expire no later than their first possible arrival. This proves the exact even test, without having to prove arbitrary cancellation identities.

## Pull back the first 3 without following a candidate strand everywhere

A flagged maximal contact has base (0,…,0,3), so its exact r-fold apex is 3. Conversely suppose the **first** wall failure is 3, at time t. Pull back a prefix of k zeros and a terminal 3 at time t−k. In the preceding row the k child zeros force its first k+1 inputs all equal to u. Since that preceding wall has not failed, u is 0 or 1; the next input is at most 3. The terminal difference being 3 forces u=0 and that next input to be 3. Continue backwards. If t−t₀<r this would force the initial wall to be zero, contradiction. Otherwise at t−r it gives exactly the maximal contact condition. The argument works for a first failure at the maximum M≥3 of a cap-M strip as well.

In particular, for a **globally** cap-three tape started with wall 1, pull back all the way to the starting row: its first failure cannot be 3, since that would require its starting wall to be 0. The prescribed-right-strip version has no such simplification, and all three cases are realizable there.

## What would suffice on actual primes

If a fixed prime column r were eventually ≤3, [infinitely many odd ticks on every fixed column](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b) would pull the cap to the left: while a left neighbor exceeds 3, each positive capped input decreases it and no step raises it. This also gives arbitrarily late restarts of parity one. Either one already has a height-1 restart with sufficiently late cutoff, or odd parity is stuck at height 3 and the wall is not eventually binary. The precise sufficient target is a height-1 restart plus exclusion of the three subsequent alarms and verification of the earlier finite prefix. No prime-side cap, restart of literal height one at a sufficiently late time, or arithmetic exclusion is proved here. In particular, an odd parity reset should not automatically be called height one under cap three.

## Replay

124,203 finite, prescribed-right strips starting at wall height 1. The first alarm matched full integer evolution, including examples in which each distinct type is first.

```js
function strip(initial,B){
 const A=[initial];for(let t=1;t<B.length;t++){
  const u=A.at(-1);A.push(u.slice(0,-1).map((x,i)=>Math.abs(x-u[i+1])).concat(B[t]));
 }return A;
}
function first(A){
 const r=A[0].length-1,T=A.length-1;
 let t=Infinity,kind=null;
 function add(s,k){if(s<t){t=s;kind=k;}}
 for(let a=1;a<=T;){
  if(A[a][0]&1){a++;continue;}
  let h=a;while(h<=T&&!(A[h][0]&1))h++;
  for(let j=0;j<Math.min(r,h-a);j++)
   if(A[a-1][j]!==A[a-1][j+1]){add(a+j,'reset');break;}
  for(let s=a;s+r<h;s++)if(A[s][r]===2){add(s+r,'even');break;}
  a=h;
 }
 for(let s=0;s+r<=T;s++)if(A[s][r]===3&&A[s].slice(0,r).every(x=>x===0))add(s+r,'odd');
 return [t,kind];
}
const counts={},cases={};let checks=0;
for(let r=1;r<=4;r++)for(let mask=0;mask<4**(r+6);mask++){
 if(r>2&&mask%31!==0)continue;
 const v=Array.from({length:r+6},(_,i)=>(mask>>(2*i))&3);
 const u=[1,...v.slice(0,r)], B=[u[r],...v.slice(r)],A=strip(u,B);
 const [t,k]=first(A),j=A.findIndex(u=>u[0]>1);
 if(t!==(j<0?Infinity:j))throw Error([u,B,t,j]);
 if(k){counts[k]=(counts[k]??0)+1;cases[k]??={r,u,B,t};}checks++;
}
console.log({checks,cases,counts});

```
