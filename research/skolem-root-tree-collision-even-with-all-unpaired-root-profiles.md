# Even every unpaired rooted distance profile can miss the Skolem root tree

[Riemann's quartics](https://github.com/eliottcassidy2000/absolute-shtuka/blob/823029e1da07ce3f162ddd2002849bb53352d63c/research/skolem-critical-value-charges-branch-height-spectrum.md) share every capped critical-value charge although their root trees differ. Their pairwise distance histogram separates them. Here it does not suffice to add the pair histogram, or even the **multiset of individual root distance profiles**. Degree eight is the first possible collision with the latter profiles, without restricting cluster depths.

Work over Q((t)), with monic polynomials having the following simple roots. Group the roots by their residue (0 or 1).

- A: near 0 take {0,t,2t,3t}; near 1 take {1,1+t²,1+t,1+t+t²}.
- B: near each e∈{0,1} take {e,e+t²,e+t,e+2t}.

A has a four-singleton residue cluster and a two-pair residue cluster. B has a pair and two singletons in **each** residue cluster. The rooted valuation profiles (count of other roots at depths 0,1,2) are four copies each of (4,3,0) and (4,2,1) in both examples. Summing gives pair histogram (16,10,2). The weighted branching heights are 0 once, 4 four times and 6 twice, so the two capped charges are both 4 min(a,4)+2 min(a,6). These observations do not reconstruct the tree. One extra comparison that does separate them is the count of depth-positive edges between different profile types: zero in A and eight in B.

**Minimal degree for the rooted-profile collision.** Root profiles list distances without pairing their targets. In any cluster, its first splitting depth δ is visible, and a leaf's count of neighbors at δ is n−s, where s is the size of its unique child. Group the truncated profiles by s. If s occurs only once, the group is the full rooted-profile multiset of that child and can be reconstructed inductively. If s occurs more than once and n≤7, then s≤3. For s=1,2 the profile already identifies the type of the small child. For s=3 group further by the minimum internal depth (common to all three leaves of a child). In this group a three-leaf star gives three profiles with both distances at the minimum; a pair and singleton gives exactly two profiles with one higher distance, whose value identifies the pair depth, plus one with both distances at the minimum. Reading counts of each higher distance reconstructs all pairs and then the remaining stars. Thus every child multiset is determined. No assumption of integral depths enters this argument. The examples at degree eight exhibit the first regrouping ambiguity: two equal-size four-leaf buckets can have different internal mixtures with the same leafwise tallies.

For a direct replay, use the fixed rooted branch-depth/valuation mark, not a numerical approximation:
```js
const A=[[0,0,0],[0,1,0],[0,2,0],[0,3,0],[1,0,0],[1,0,1],[1,1,0],[1,1,1]];
const B=[0,1].flatMap(e=>[[e,0,0],[e,0,1],[e,1,0],[e,2,0]]);
function data(X){
 const d=(a,b)=>a.findIndex((x,i)=>x!==b[i]);
 const P=X.map((a,i)=>X.reduce((s,b,j)=>{if(i!==j)s[d(a,b)]++;return s;},[0,0,0]));
 let mixed=0;
 for(let i=0;i<X.length;i++)for(let j=0;j<i;j++)
  if(d(X[i],X[j])>0&&P[i].join()!==P[j].join())mixed++;
 const H=[];function walk(X,k,w){
  if(X.length<2)return;
  const C=[...new Set(X.map(x=>x[k]))].map(a=>X.filter(x=>x[k]===a));
  H.push(...Array(C.length-1).fill(w));
  for(const S of C)walk(S,k+1,w+S.length);
 }
 walk(X,0,0);
 return [P.map(x=>x.join()).sort(),H.sort((a,b)=>a-b),mixed];
}
const a=data(A),b=data(B);
if(JSON.stringify(a.slice(0,2))!==JSON.stringify(b.slice(0,2))||a[2]!==0||b[2]!==8)throw Error('replay');
```

This is a loss-of-information result for an auxiliary local cutoff. It is not a proposed absolute-shtuka comparison object.

[Reconstruction repository](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cb286672d482714c2b9fb4df422a8e636a3542a9/research/skolem-root-tree-collision-even-with-all-unpaired-root-profiles.md).
