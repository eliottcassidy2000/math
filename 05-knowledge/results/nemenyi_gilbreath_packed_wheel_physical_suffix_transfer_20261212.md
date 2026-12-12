# Physical suffix bounds on the cap-18 parity wheel

This is a computational companion to the [710-site exclusion](nemenyi_gilbreath_flat84_physical_pair_prefilter_depth707_20261212.md). It strengthens the suffix bound during the common-phase search, not just the test used to enter that search.

If the known prefix has earliest unconsumed indices i,j in two lane windows, any realizing physical continuation must live in their suffix rectangle. Reverse the two-lane linked alignment recursion: D(p,q) is the longest linked common string **starting at that matching pair**, with later indices within the 18-gap rectangle. S(i,j) takes the maximum of D over p≥i,q≥j; it is the maximum common physically linked string anywhere in those suffixes. The phase DFS may reject whenever S(i,j) is shorter than the unassigned shared prefix length. This is a necessary relaxation: it does not require the candidate suffix's first jump to join the particular greedy prefix, and does not assert that the different lane pairs can all be realized together. For fixed cap, calculate the bound in one pass over the rectangular board, with a sliding maximum in the second lane of each row.

The wheel lift encodes each ordinary gap divided by two in one nibble. Entries are 1 through 9, so a final zero nibble uniquely marks padding and no length or gap information is lost. Store the lexicographically smaller packed forward/reverse string. For subsequent primes all relative phases are tried, so the absolute origin is immaterial; and a feasible selected word retains periodic parity under reversal. The paired necessary screen can be applied after each lift from 61 onward before the final prime, with skipped too-wide screens counted as kept rather than rejected.

## Controls

At **790 sites on 73#**, after the early paired filters, 1,122 components reach the last lift result; 790 of those fail the physical pair test after ordinary LCS, and 125 enter phase search. The strengthened run closes with no survivor and no guard stop in 79,455 nodes, and uses at most 20 phase bits. The [earlier unfiltered 790-site control](https://github.com/eliottcassidy2000/math/commit/820a9e67bec316fee7699b27a5baae96ff544f95) visited 3,099,558 search nodes. The comparison measures the combined early and late filters, not the suffix test in isolation, and it is a node-count comparison, not a wall-clock speed claim. This control does not improve the current depth bound.

The [native replay](nemenyi_gilbreath_physical_suffix_and_packed_wheel_20261212.cpp) is C++20 with OpenMP; pass `790 4 73` for this row. Independently checked every suffix value on 447,295 small rectangles against a direct forward recurrence:

```js

function whole(x,a,y,b,G){
 const M=x.length,N=y.length,H=Array.from(x,()=>Array(N).fill(0)),S=Array.from({length:M+1},()=>Array(N+1).fill(0));
 for(let i=M-1;i>=0;i--){let hi=i;while(hi+1<M&&x[hi+1]-x[i]<=G)hi++;
  const Q=[],R=[];let f=0,t=0,p=N-1;
  for(let j=N-1;j>=0;j--){
   let u=0;if(a[i]===b[j]){for(let k=i+1;k<=hi;k++)u=Math.max(u,H[k][j]);u++;}
   S[i][j]=Math.max(u,S[i+1][j],S[i][j+1]);
   while(f<t&&R[t-1]<=u)t--;Q[t]=j;R[t++]=u;
   if(j){while(y[p]-y[j-1]>G)p--;while(f<t&&Q[f]>p)f++;H[i][j-1]=f===t?0:R[f];}
  }
 }return S;
}
function literal(x,a,y,b,G){
 const H=Array.from(x,()=>Array(y.length).fill(0));let z=0;
 for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)if(a[i]===b[j]){
  let v=1;for(let k=0;k<i;k++)if(x[i]-x[k]<=G)for(let l=0;l<j;l++)if(y[j]-y[l]<=G)v=Math.max(v,H[k][l]+1);
  H[i][j]=v;z=Math.max(z,v);
 }return z;
}
let s=7365453;const rnd=n=>{s^=s<<13;s^=s>>>17;s^=s<<5;return (s>>>0)%n;};let checks=0;
for(let c=0;c<4000;c++){
 function gen(){const x=[],a=[];let t=0;for(let n=1+rnd(18);n--;){x.push(t+=1+rnd(12));a.push(rnd(2));}return [x,a];}
 const [x,a]=gen(),[y,b]=gen(),G=1+rnd(24),S=whole(x,a,y,b,G);
 for(let i=0;i<=x.length;i++)for(let j=0;j<=y.length;j++){
  if(S[i][j]!==literal(x.slice(i),a.slice(i),y.slice(j),b.slice(j),G))throw Error([x,a,y,b,G,i,j]);
  checks++;
 }
}
console.log(checks);

```

### Full 700-site cross-check

Both the ordinary-suffix and linked-suffix builds independently close the 700-site threshold, hence give the same depth 697 ceiling. The lifts and initial filters are identical: 372,570 final boards, 174,744 additional linked-pair failures, and 111,865 phase entries. Replacing the ordinary suffix bound by the physical two-lane table reduces the complete search from **990,480,729 to 718,450,619 nodes** (27.5% less) and from **494,523,865 to 337,683,856 gap calls** (31.7% less). It records 312,858,772 gap rejections and at most 48 assigned bits. Both have zero survivors and zero guard stops. This benchmarks the new suffix bound with the other filters fixed. Run this file with `700 4 73` for the new row; see [the ordinary-suffix certificate](nemenyi_gilbreath_flat84_packed_pair_screen_depth697_20261212.md) for the comparison.
