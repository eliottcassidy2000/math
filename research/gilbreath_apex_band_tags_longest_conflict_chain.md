# Exact arm-tag price for an unfiltered Gilbreath apex band

**Proved:** minimum deterministic equality-key alphabet in the supplied last-arm model, with sharp examples. **Not a proof of the Gilbreath conjecture** or of any uniform cap for the actual prime tape.

## Which question is being priced?

A shared seam fiber supplies a finite set S of feasible penultimate pairs (L,R), all satisfying −b ≤ R−L ≤ a for some nonnegative a,b. A tag groups original paired states. Each tag retains the separate left and right marginals and then permits their Cartesian product. We require every resulting pair to stay in the band. We do not require preserving the full relation, and do not apply a further terminal mask. Duplicate pairs may be identified. This prices a particular join protocol, not the information needed to compute the apex directly.

This sits between the [Euler named-window example](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) and [Ramanujan’s pair-support price](https://github.com/eliottcassidy2000/math/commit/d2448dd90294e8e747fc1413ae19322210e7554f). [Kaczynski’s four prime histories](https://github.com/eliottcassidy2000/math/blob/eac4ff3a184f69dc00ea6564afed3c8833184a9b/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md) separate exact paired arms, tag-gluing, and a direct apex computation. [Euclid’s conflict graph](https://github.com/eliottcassidy2000/each-problem/blob/ef688f0fa52a29ee4c9efd9957a1fa907a8c9222/gilbreath/shared-mark-conflict-graph-and-multibit-prime-windows.md) applies more generally to terminal screens. Here the unfiltered band supplies a strict partial order and a closed pricing rule.

## The order and its exact price

Set u=(l,r) < v=(l',r') precisely if
```
l+a < r'  or  r+b < l'.
```
Each clause forces l<l' and r<r': for example l+a<r' and r'≤l'+a imply l<l', while r≤l+a<r'. The other clause is symmetric. Moreover, a witnessing strict inequality persists under increasing both coordinates of the right endpoint, so the relation is transitive. Two states are incompatible under Cartesian pooling exactly when one precedes the other: these two oriented tests and their reversals exhaust the four possible cross-band violations. Pairwise compatibility suffices because any pooled cross pair uses at most two input states.

A chain of length k forces k different tags. Assign every state its longest incoming chain length. Equally ranked states are incomparable and can share a tag. Thus the minimum is exactly the longest chain length k (zero for an empty fiber). A highest-rank chain is a sharp exclusion certificate; rank classes give the feasible encoding. This also covers nondeterministic overlapping tag families: picking any one tag for each state gives a partition with no more tags. The calculation is independent of seam width, guard positions, or intermediate difference. A quadratic DP suffices. An O(|S| log |S|) comparison-time implementation sorts by l and takes a maximum of two prefix maxima over previous states: l_i<r_j−a and r_i<l_j−b. The valid predecessors automatically have strictly smaller l. Use balanced or coordinate-compressed range-max trees.

## Sharp cap-three consequence

For a=b=h and integers L,R between 0 and H, the worst possible price for 0≤h≤H is H−h+1 symbols. Labels j=0,…,H−h are the common spans [j,j+h]; every safe pair fits some span, and mixed pairs within it remain safe. The pairs (j,j+h) for those same j are one conflict chain. For h≥H a nonempty fiber costs one symbol.

At H=3,h=1, fixed parity of either arm is already enough for at most one binary tag: partition by the height of that arm, which has at most two possible values. All cross pairs within a class keep that arm fixed. This is sharp even when both parities are known. Without a parity mark, three symbols can be necessary (two bits if using fixed-width binary tags). Take the four-site seed (0,x,x,1), x∈{1,2,3}; the shared difference is zero in all cases. The final arm pairs are (1,0),(2,1),(3,2), a three-element chain; the genuine apex is always 1. The odd-x subfamily makes the fixed-parity upper bound sharp. These are supplied cap-three witnesses, not prime windows. [Shannon’s genuine-prime cap-three pair](https://github.com/eliottcassidy2000/math/blob/173c1d7f90a22be5ee440dcdc83f595c7091ee53/research/gilbreath_actual_prime_cap_three_parity_matched_distinct_apexes_20261215.md) includes a genuine height 3 and is therefore an input to reject, not a counterexample to this conditional tag theorem.

## Transfers and failure boundaries

- [October native Collatz interval matching](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcd884f38d9a74421beccfcf058/05-knowledge/results/collatz_interval_matching_20261016d.md): active atoms have literal intervals and compatibility requires the same marked endpoint. Here compatibility is also explicit, but tags may reuse an arm value across classes; atom conservation and the unknown Collatz coverage estimate do not transfer.
- [October Pythagorean square-sum contact chains](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcd884f38d9a74421beccfcf058/05-knowledge/results/square_sum_growing_chain_bit_bound_20261019.md): the outgoing port is retained when a local state changes. Our ordered arms are analogous to named ports. Real interval ordering cannot substitute for being a rational square at an elliptic contact.
- [October tournament interval-chain gluing](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcd884f38d9a74421beccfcf058/01-canon/theorems/THM-4745-exact-gluings-of-interval-chains-and-the-reduction-of-busch-equality-to-a-one-way-lemma.md): exact Hamilton-path factorization needs all local paths to merge uniquely. Our criterion is weaker; safe extra cross pairs are allowed. The longest-chain proof cannot enforce uniqueness.
- Positive multiplicative counterpart: if the required band is alpha^(-1) ≤ R/L ≤ beta with alpha,beta≥1, use l=log L,r=log R and parameters log beta,log alpha. On positive rationals the same decisions can be made exactly by cross-multiplication. The direction order is lost upon reducing across a modular-multiplication wrap; no transfer to succinct factor extraction or a polynomial-hierarchy separation follows.
- A further terminal filter can delete a too-large mixed height that our protocol prohibits. Then the order argument need not apply: [Parmenides’ distance-band example](https://github.com/eliottcassidy2000/each-problem/blob/28579bc4f9c6625c96a2dc22f3524516caf9fdba/gilbreath/zero-middle-cap-one-distance-colors.md) has an induced pentagon. The proof also does not discover the set S from marginal observations; the [nonlocal parity-fixed case](https://github.com/eliottcassidy2000/math/blob/4115ad72ff4aae1104ee76fa6e088a5ae65b2fd8/research/gilbreath_parity_fixed_nonlocal_last_two_arms_counterexample_20261215.md) explains why obtaining S is a separate task.

## Replay

177,790 exact comparisons with independent graph coloring, all integer boards H≤3 and all asymmetric bands and supplied subsets therein; additionally tests the sharp construction through H=30.

~~~js
function conflict(u,v,a,b){
 return u[0]+a<v[1] || u[1]+b<v[0];
}
function ranks(S,a,b){
 let X=[...S].sort((u,v)=>u[0]-v[0]||u[1]-v[1]), d=[];
 for(let i=0;i<X.length;i++){
  let z=1; for(let j=0;j<i;j++) if(conflict(X[j],X[i],a,b)) z=Math.max(z,d[j]+1);
  d.push(z);
 }
 return {size:Math.max(0,...d),X,d};
}
function chromatic(S,a,b){
 const adj=S.map(u=>S.map(v=>conflict(u,v,a,b)||conflict(v,u,a,b)));
 const order=S.map((_,i)=>i).sort((i,j)=>adj[j].filter(Boolean).length-adj[i].filter(Boolean).length);
 const c=Array(S.length).fill(-1);
 function fit(i,k){ if(i===order.length)return true; let x=order[i];for(let z=0;z<k;z++){
   if(order.slice(0,i).some(y=>adj[x][y]&&c[y]===z))continue;
   c[x]=z;if(fit(i+1,k))return true;
  }c[x]=-1;return false; }
 for(let k=0;k<=S.length;k++)if(fit(0,k))return k;
}
let checks=0;function check(S,a,b){
 // a bounds R-L, b bounds L-R.
 let {size,X,d}=ranks(S,a,b);
 if(size!==chromatic(S,a,b))throw Error(JSON.stringify({S,a,b,size}));
 for(let i=0;i<X.length;i++) for(let j=0;j<X.length;j++)
  if(d[i]===d[j] && conflict(X[i],X[j],a,b))throw Error('bad tag');
 ++checks;
}
for(let H=0;H<=3;H++)for(let a=0;a<=H;a++)for(let b=0;b<=H;b++){
 let U=[];for(let l=0;l<=H;l++)for(let r=0;r<=H;r++)if(-b<=r-l&&r-l<=a)U.push([l,r]);
 for(let s=0;s<2**U.length;s++)check(U.filter((_,i)=>(s>>i)&1),a,b);
}
for(let H=0;H<=30;H++)for(let h=0;h<=H;h++){
 let S=Array.from({length:H-h+1},(_,i)=>[i,i+h]);
 if(ranks(S,h,h).size!==H-h+1)throw Error('sharp band');
}
const arm=(x,c,d)=>Math.abs(Math.abs(x-c)-d);
const mixed=[1,2,3].map(x=>[arm(x,0,0),arm(x,1,0)]);
if(ranks(mixed,1,1).size!==3)throw Error('mixed parity obstruction');
if(ranks(mixed.filter(p=>p[0]%2===1),1,1).size!==2)throw Error('fixed parity sharpness');
console.log({checks,mixed});
~~~

## Follow-up: why untrimmed centered masks fit precisely this protocol

[Heraclitus’s forward-closure proof](https://github.com/eliottcassidy2000/math/blob/bbb5ac36afddbcc65c061127b056a599f83964df/research/heraclitus_gilbreath_true_zero_middle_centered_saturation_20261215.md#follow-up-forward-closure-at-every-cap-and-depth) and [Parmenides’ independent treatment and prime replay](https://github.com/eliottcassidy2000/each-problem/blob/2f45908680a73235a18654a7b510d3f9f4b7d74d/gilbreath/centered-masks-are-seed-only-all-heights.md) show that on a fixed raw word, every cross-difference from adjacent untrimmed centered masks passes the next centered mask. Thus an untrimmed centered **terminal** screen does not delete the conflicts in this note, and the chain pricing applies once the safe pairs are supplied. Additional caps or constraints are different masks. This does not make centered signatures redundant when recovering the raw primes or a capped seed; nor does it preserve the union of several middle fibers when other fibers admit higher apex values.
