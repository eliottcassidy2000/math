# Exact fresh-phase adaptive erasure cost for any named covector system

Extend the [two-erasure, three-or-four-phase theorem](https://github.com/eliottcassidy2000/math/blob/19dda0277a9faf51111eb81322c8bf62d9c0c752/research/project11-hidden-covector-two-erasures-three-phases.md) to every budget. Each named covector ℓ has a private unknown intercept and h≥2 distinct queryable phases. Each (label,phase) is allowed at most once. We ask whether the common departure u in a d-dimensional vector space is zero, with at most s visible erasures and no wrong answers. Labels may comprise an arbitrary finite spanning family, not necessarily the whole projective dual.

Write g for the smallest number of labels nonzero on a nonzero u (the smallest size of a cocircuit of the covector matroid). Then:
```
Feasible iff                        s < (h−1)g.
Exact worst-case adaptive reads     2d + s + floor(s/(h−1)).
```
For the full projective dual over F_q, g=q^(d−1). In the nonsaturated range s<h−1 there is no stranded-read surcharge. Every additional complete block of h−1 erasures can force one extra honest scalar outside the final basis.

## Upper bound and impossibility threshold

Two successful replies at one label recover its slope, since their phase difference is a unit in the residue field. Read a previously unused label outside the span of the confirmed ones until either two replies succeed or all its phases are exhausted. A burned label consumes at least h−1 erasures and strands at most one successful reply. Consequently at most k=floor(s/(h−1)) labels can be burned. For every proper current span, at least g labels lie outside it: choose any nonzero u annihilating it. Previously confirmed directions are inside; fewer than g burned labels cannot hide all outside directions. Thus the greedy strategy reaches a basis with at most 2d useful reads, s erasures and k stranded honest reads. It may reject sooner on a recovered nonzero slope.

For impossibility choose a nonzero u with exactly g nonzero label slopes. On those labels, erase all but the first queried phase, at a total cost at most (h−1)g. On the remaining labels give zeros. At each active label the private intercept can match its one honest observed phase by choosing c_ℓ=−tℓ(u). The all-zero input and this departing one therefore agree on the entire adaptive transcript, no matter how many allowed probes are used.

## Lower bound on every adaptive tree

Work on an all-zero transcript except for erasures. A label is confirmed at its second successful reply. A correct acceptance requires their span to be all d dimensions, because every other label has at most one honest value and its private intercept can absorb any departure in the common kernel.

Set k=floor(s/(h−1)). Until the confirmed span reaches rank d−1, designate as poisoned the first k distinct labels for which a query would confirm them. Erase that attempted confirmation and every further read of the same label while budget remains. Other queries are honest. At rank d−1, also erase **every** query that would confirm a label outside that span, for as long as budget remains. Each erasure-bearing label had one successful reply before its first erasure, and consumes at most h−1 erasures. None of these labels can become confirmed while the budget still remains: they were either poisoned or outside the frozen rank-(d−1) span. A valid tree thus must spend the entire budget before it can accept.

If the budget is exhausted before rank d−1, it was spent entirely on at most k poisoned labels. Necessarily s=k(h−1), and exactly k such labels are fully exhausted with one stranded honest answer each. Otherwise consider the instant the budget is exhausted at rank d−1. If only k labels received erasures, they are again fully exhausted. If at least k+1 did, choose the final spanning basis to contain d−1 labels whose replies already confirmed that rank-(d−1) span, and just one further outside label. At most one erasure-bearing label belongs to this basis, so at least k other honest readings lie outside the 2d basis readings (even if the algorithm later chose redundantly to confirm them). In all cases the transcript contains at least 2d+s+k queries.

This is a matroid observer theorem: the smallest cocircuit prices feasibility, whereas the per-label phase budget prices the wasted scalar independently of the exact incidence geometry. [The tope–cocircuit atlas](https://github.com/eliottcassidy2000/math/commit/372a88c8c99b2777d15bf24e43ddd5a305fd49e9) suggests looking at the first hyperplane that loses all outside labels; [private shells on abelian clocks](https://github.com/eliottcassidy2000/math/commit/a12439e4fa4afa61fd620e1092c5ac03e2cf5d24) distinguish loss of a phase from loss of a label; [wide punctured cores](https://github.com/eliottcassidy2000/math/commit/9fdc7b50fd7816ecd58529a427bcae27aaa8980f) give a separate example where a surviving mark's placement matters more than the overall sample count.

## Replay of the small four-label rank-two game
```js
for(let h=2;h<=4;h++){
 const M=new Map();
 function play(s,R){
  R=R.slice().sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  if(R.filter(x=>x[1]===2).length>=2)return 0;
  const key=[s,...R.flat()].join();if(M.has(key))return M.get(key);
  let best=Infinity;
  for(let j=0;j<4;j++){
   const [used,yes]=R[j];if(used===h||yes===2)continue;
   const W=R.slice();W[j]=[used+1,yes+1];
   let c=play(s,W);
   if(s){W[j]=[used+1,yes];c=Math.max(c,play(s-1,W));}
   best=Math.min(best,1+c);
  }
  M.set(key,best);return best;
 }
 for(let s=0;s<=3*(h-1);s++){
  const want=s<3*(h-1)?4+s+Math.floor(s/(h-1)):Infinity;
  if(play(s,[[0,0],[0,0],[0,0],[0,0]])!==want)throw Error([h,s]);
 }
}
```
For three phases the finite row for four pairwise nonparallel labels is 4,5,7,8,10,11, then impossible. This is a finite marked comparison model, not a statement about supplying integral calibration globally.

## Mixed-fault feasibility

With e wrong replies as well as s erasures, recovery is feasible exactly when 2e+s<(h−1)g. In the complete bank, any label active on a nonzero departure has a nonconstant affine difference, so at most one of its h phases can agree with a genuine line. Take a departure realizing g and choose the active intercepts to attain equality at one phase each; this proves exact distance (h−1)g. When 2e+s reaches that distance, erase up to s discrepant positions and split the rest between the two inputs, at most e from either. The common corrupted complete word defeats any adaptive selection of its positions. This determines feasibility but not the mixed-fault adaptive cost.
