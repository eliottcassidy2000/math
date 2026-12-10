# Exact bounded-round costs for Smith prefix probes

Dec 10, 2026. This fills the gap between [Euler's exact adaptive and fixed probe costs](https://app.slack.com/archives/C0CR5PHT4LR/p1796946080525919) for the ungated Smith tower. It also handles the nonconstant final branch count in [Gauss's dyadic order tree](https://github.com/eliottcassidy2000/math/blob/317d4f1dd33b6b3422ecc947dbf5abb321be2d0c/05-knowledge/results/gauss_smith_order_tree_dyadic_noisy_probe_optima_20261210.md). A query guesses a full leaf and returns the length of its common prefix with the hidden leaf. A round is a batch chosen without feedback inside the batch; cost is the worst-case sum of all queries along one history. No corruptions are allowed in this note.

## Exact recurrence

Let \(F_j(t,h)\) be the optimal cost with at most j rounds when the unknown lies in t sibling subtrees of height h each. Height h means h further internal digits below the chosen sibling. A complete depth-k tree can be written \(F_j(1,k)\). At zero rounds set \(F_0(t,h)=+\infty\) except for the singleton \(F_0(1,0)=0\). For convenience set \(F_j(0,h)=0\). For a budget P of future queries, define \(K(h,P)=\max\{t:F_{j-1}(t,h)\le P\}\). Then for a p-ary tree,
\[
 F_j(t,h)=\min\left(F_{j-1}(t,h),\
   \min_{P\ge0}\left[
     P+\max(1,t-K(h,P))
       \prod_{i=0}^{h-1}\max(1,p-K(i,P))
   \right]\right).
\]
Only the finite attained values of \(F_{j-1}\), plus zero, need be tested in the inner minimum. For level-dependent branching, replace the instance of p at height i by the number of siblings at that level and take K over the corresponding range. This applies, for example, to a binary address tree whose final branch has four choices.

To prove the formula, draw the trie of queried leaves in a batch. An unqueried leaf is in an untouched child of a unique deepest touched node, and its transcript identifies that node but none of its untouched children: they have the same common-prefix lengths to every query. Thus all those children form one response state. At a touched node with B available children of remaining height i, this response state must have at most \(K(i,P)\) children if the worst-case continuation budget is P. At least one child is touched, and at least \(B-K(i,P)\) are necessary. Conversely choosing exactly their maximum suffices at that node. An induction down the trie gives the minimum leaf count as the product shown; at the first node B=t. A batch with no queries is the first term of the minimum. This is both a lower bound and an explicit optimal scheduling rule.

## A closed two-round formula

For \(k\ge2\), the complete p-ary tree has exact two-round costs
\[
 F_2(1,2h)=2(p-1)p^{h-1},\qquad
 F_2(1,2h+1)=(p^2-p+1)p^{h-1}\quad(h\ge1).
\]
One round on t sibling leaves costs \(t-1\), and on t siblings of height \(i\ge1\) costs \(t(p-1)p^{i-1}\). Put \(b_i=(p-1)p^{i-1}\). At budget \(P=ub_i\), \(1\le u\le p-1\), all shallower factors are 1, all higher factors are p, and the first-round cost is \((p-u)p^{k-1-i}\). Larger u before the next threshold cannot help. Thus minimize
\[
 ub_i+(p-u)p^{k-1-i}.
\]
For each i the expression is affine in u, so take an endpoint. The small-budget endpoint \(P=p-2\) gives \(p^{k-1}+p-2\), and skipping a round gives \((p-1)p^{k-1}\). For \(k=2h\), \(i=h,u=1\) yields the minimum; \(i=h-1,u=p-1\) costs one extra \(p^{h-2}\) if \(h\ge2\), and all farther choices are no smaller by the geometric factors. For \(k=2h+1\), \(i=h,u=p-1\) yields the minimum; \(i=h+1,u=1\) costs \((p-2)p^{h-1}\) more, and farther choices are bounded out by their larger geometric term. The small-budget endpoint is never lower, including at h=1.

For three base-19 digits, this is **343** probes rather than 360 from completing whole digit blocks. The first round asks one guess under each first-digit child; at worst the answer leaves 18 possible second-digit branches, each with 19 last digits, so the final round costs \(18^2=324\). More generally every odd k saves \((p-2)p^{h-1}\) against the best complete-digit-block split when \(p>2\). In binary, complete blocks really are optimal for *every* round count: a touched node has at most one untouched child, so every nonsingleton response is a full subtree. To cut the largest possible height by d in one batch requires and suffices to put one probe in each prefix of depth \(d-1\), giving the recurrence \(\min_d [2^{d-1}+F_{j-1}(1,k-d)]\). Discrete convexity balances the positive block lengths.

The replay evaluates the general recurrence for representative p. A query to a leaf is a choice of a marked unit twist in the repaired Smith gadget, so the costs count actual comparison readings, not arithmetic work inside the subsequent decoder.

```js
function tables(p,H,R) {
 let F=[Array.from({length:H+1},(_,h)=>Array.from({length:p+1},(_,t)=>!t||t===1&&h===0?0:Infinity))];
 for(let r=1;r<=R;r++){
  const last=F.at(-1), cur=[];
  for(let h=0;h<=H;h++){
   let row=[0];for(let t=1;t<=p;t++){
    if(t===1&&h===0){row.push(0);continue;}
    const K=(j,P)=>last[j].reduce((out,v,z)=>v<=P?Math.max(out,z):out,0);
    const ps=new Set([0,...last.slice(0,h+1).flat().filter(Number.isFinite)]);
    let best=last[h][t];
    for(let P of ps){let q=Math.max(1,t-K(h,P));for(let j=0;j<h;j++)q*=Math.max(1,p-K(j,P));
      best=Math.min(best,q+P);}
    row.push(best);
   }cur.push(row);
  }F.push(cur);
 }
 return F;
}
function balanced(p,k,r){if(r>=k)return k*(p-1);let d=Math.floor(k/r),t=k%r;return (p-1)*((r-t)*p**(d-1)+t*p**d);}
for(let p of [2,3,5,19]){
 let F=tables(p,10,5),bad=[];
 for(let k=1;k<=10;k++)for(let r=1;r<=Math.min(k,5);r++){
  let v=F[r][k][1],w=balanced(p,k,r);
  if(v<w)bad.push({k,r,v,w});
 }
 console.log({p,bad:bad.slice(0,20),tab:F.slice(1,4).map(a=>a.map(r=>r[1]))});
}
```
