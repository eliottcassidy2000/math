# Unequal Syracuse prefixes can have zero carry

2026-12-11. **PROVED correction and finite recheck.** The dyadic predecessor classification in [Lagrange's note](lagrange_syracuse_dyadic_predecessor_mixed_guard_through_28_20261211.md) is correct, but its `if(!v)return i===j` pruning is not. The repaired search keeps the original [Riemann carry semantics](riemann_syracuse_reverse_carry_mixed_guard_through_22_20261211.md). With that repair the tested values at delays 39–50 agree with the cited table, and the upper bound G(51)≤30 improves to **G(51)≤29**. The remaining possible valuation 29 is not settled by this check. No new statement about Collatz convergence is involved.

## Minimal counterexample and a terminal-slot test

Write the rational address without the common 2^d factor as
```
A(j_1,...,j_h)=Σ_(r=1)^h 2^(−r)(3/2)^(j_r)
```
with nondecreasing zero-based slots. Then A(0,0)=1/2+1/4=3/4=A(1), so the reverse state (2,1,0) is reachable. This is not confined to count gap one: the pair of slot lists (1,1,1,1,1,3) and (0,0,2,5) has lengths 6 and 4 and common address 771/512. Replacing the first list by (1,1,1,1,1,2,2) preserves that address, giving count gap three. Appending a common *initial* group before shifting either example forward propagates each to arbitrarily large counts. These are prefix collisions with different counts, not counterexamples to injectivity of the rational address at a fixed count.

The last delay on each side contributes its unique term of lowest 2-adic valuation. Thus two nonempty histories of lengths i>j with equal address must have last slot u on the larger-count side and u+i−j on the other, because their valuations are −i−u and −j−(u+i−j) respectively. Also
```
2^(−j)(3/2)^(i−j) ≤ 1−2^(−i),
```
by comparing the final term of the smaller-count side with the height bound of the other. For j=1 these force i=2 and both delays on the first side to share a slot, followed one slot later by the singleton on the other. For equal counts, cancel common terminal delays until any residual lists have unequal last slots. The last-term denominator test then excludes a nontrivial exact equality.

## Repairing the search

A zero carry with i=j can still end the search via identical prefixes. With i≠j it must be handled like other states: reject only the zero idle step, which is the trivial self-loop and can be dropped. Keep both dyadic boundary segments and the even diagonal segment. If U=0 the previous state can be the origin, as in Lagrange's classification. For all other steps the counts strictly drop, or (in an idle step) the nonzero carry magnitude grows by 3/2 to the height cutoff. If recovering a witness, continue through unequal zero states rather than ending reconstruction early.

Independent corrected recomputation gave:
```
d      39 40 41 42 43 44 45 46 47 48 49 50
G(d)   22 23 23 23 24 25 26 26 26 27 28 28
```
At d=51, the height cutoff allows exactly one primitive positive candidate for s=31 and two for s=30. All three fail with the corrected predicate. This also separately checks the high-valuation exclusion used in the mixed table, without relying on the false pruning.

## Replay

The two targeted exclusions at 51 run quickly; the full table uses substantial memoization. All Number arithmetic in the search is exact at these budgets: the integer power and carry combinations stay below 2^53, and intermediate fractional divisions are dyadic. The rational witnesses use BigInt.

```js
function make(D){
const P=Array.from({length:D+1},(_,i)=>2**i),memo=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map));
function yes(i,j,v){
 if(i<j)return yes(j,i,-v);
 if(i===j&&!v)return true;
 if(v%2||3*v>2*(P[i]-1)||-3*v>2*(P[i]-P[i-j]))return false;
 const C=3*v/2+1-P[i-j];if(C===0)return true;
 const M=memo[i][j];if(M.has(v))return M.get(v);
 let w=C,k=0;
 for(;k<=i&&w%2===0;k++,w/=2)
   if(i-k<=j&&yes(i-k,i-k,w)){M.set(v,true);return true;}
 if(k<=i){
  let g=i-k;
  for(let b=Math.min(j,g-1);b>=0;b--)if((g!==i||b!==j||v!==0)&&yes(g,b,w-1+P[g-b])){M.set(v,true);return true;}
  if(g<=j)for(let a=g-1;a>=0;a--)if(yes(a,g,w-P[g-a]+1)){M.set(v,true);return true;}
 }
 M.set(v,false);return false;
}
return yes;
}
function raw(A,D,k){return A.reduce((s,j,i)=>s+3n**BigInt(j)*2n**BigInt(D-i-1+k-j),0n);}
for(const [A,B] of [[[0,0],[1]],[[1,1,1,1,1,3],[0,0,2,5]],[[1,1,1,1,1,2,2],[0,0,2,5]]]){
 const k=1+Math.max(...A,...B);
 if(raw(A,A.length,k)!==raw(B,A.length,k))throw Error("zero collision");
}
const yes=make(51);
if(!yes(2,1,0))throw Error("reachable unequal zero");
for(const [s,t] of [[30,2],[31,1]]){
 let n=0,g=3**s;
 for(let a=1;3*a*g<2**51-1;a++)if(a%3){
  n++;if(yes(51,51,2*a*g))throw Error([s,a]);
 }
 if(n!==t)throw Error([s,n]);
}
// Optional (substantial memory): start a fresh Node process for large slices.
function best(d,canReach){
 for(let s=31;s>=0;s--){
  let g=3**s;
  for(let a=1;3*a*g<2**d-1;a++)if(a%3&&canReach(d,d,2*a*g))return s;
 }
 return -1;
}
```
