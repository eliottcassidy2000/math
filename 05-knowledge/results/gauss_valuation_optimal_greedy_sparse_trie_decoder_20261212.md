# Sparse, query-optimal decoding for the multi-lie valuation tree

The [exact labelled budget](https://github.com/eliottcassidy2000/math/commit/f80894c67eb2b0404b12df02e58797109af5eeb8) is (p−1)h+pk, by querying a leaf of largest remaining lie allowance. The formulation as a table on all p^h leaves is unnecessary. With Q issued queries there is an implementation keeping at most **1+Qh trie vertices**, using O(h log(p+1)) elementary word operations per query and update and O(Qh) machine words of storage. It uses the same exact greedy queries, not an approximation or a new query bound.

## A reply is two signed prefix updates

Set the global baseline to k−q after q replies. Store a signed tag at some prefixes. The allowance of a word is the baseline plus the sum of tags along its path. Initially the only explicit vertex is the root, with tag zero.

For query w and reply l<h, consistency means that the common l-prefix is correct and the next digit is different. Add one at w[:l] and subtract one at w[:l+1]. For l=h add one at the leaf w. In either case decrement the baseline. The tag update gives an extra one exactly to every leaf consistent with the reply. Both marked updates lie on the queried path, so materializing the whole path inserts at most h vertices. Any not-yet-materialized child denotes a complete subtree of identical relative score zero, regardless of how many leaves it represents. An out-of-range reply, if allowed, is an unconditional lie and only decrements the baseline.

At each explicit vertex store the **two largest suffix scores of distinct leaves**, including the tag of that vertex but no ancestor tags. For an internal vertex these are its tag plus the largest two entries in the union of its children's pairs. An implicit child contributes two copies of zero if it has at least two leaves, otherwise one. Thus the suffix-score aggregate can be maintained by a balanced tree on the pairs from explicit children and a separate ordered set of intervals of missing digits. It is never necessary to store all p children: to get the largest two scores, the implicit contribution needs at most the first two missing digits. Each insertion updates one missing-digit interval and one child aggregate. Along a queried path, only O(h) vertices require changes in their child aggregates, each of cost O(log(p+1)). With tie-breaking by smaller digit and path order, a top-score leaf is reconstructed in O(h) operations, padding an implicit subtree with its lexicographically first completion. The global second score plus baseline tests for uniqueness, with no scan and with ties counted as distinct leaves.

This is an exact finite instance of retained information under composition: a reply need not be expanded into its p−1 sibling branches. Its signed difference of two overlapping prefix cylinders is enough to carry every future max-allowance query. It does **not** identify the optimal sign-quotient query budget. One optional use on a scalar quotient of size at most m is to aggregate the top m+1 distinct leaves instead: if there are more than m feasible leaves they cannot be one orbit, otherwise one can check the surviving leaves explicitly. This yields an efficient stopping test, not a quotient-optimal policy.

## Replay

The dependency-free JavaScript below uses the same sparse trie but scans the materialized children in each local recomputation instead of implementing balanced trees, so it demonstrates the space invariant and exact policy rather than the optimized logarithmic factor. It compares both top scores and both selected leaves with literal dense tables after 4,968 complete query/reply steps across 550 seeded transcripts. Then it works at p=11,h=80,k=8, over 11^80 possible labels. That seeded transcript identifies the word in 402 reads, materializing only 16,554 vertices; the certified worst-case read count for this configuration is 888.

```js
function sparse(p,h,k){
 let nodes=0,t=0;
 function make(d){nodes++;const n={tag:0,c:new Map,top:[]};pull(n,d);return n}
 function pull(n,d) {
   if(d===h){n.top=[{s:n.tag}];return;}
   const r=[];
   for(const [i,c] of n.c)for(let j=0;j<c.top.length;j++)r.push({s:c.top[j].s,i,j,known:true});
   let slots=2;
   for(let i=0;i<p&&slots>0;i++)if(!n.c.has(i)){
      r.push({s:0,i,j:0,known:false});slots--;
      if(d+1<h&&slots>0){r.push({s:0,i,j:1,known:false});slots--;}
   }
   r.sort((a,b)=>b.s-a.s||a.i-b.i||a.j-b.j);
   n.top=r.slice(0,2).map(a=>({...a,s:a.s+n.tag}));
 }
 const root=make(0);
 const rank=()=>root.top.map(a=>a.s+k-t);
 function center(j=0){
   let n=root,word=[];
   for(let d=0;d<h;d++){
    const a=n.top[j];word.push(a.i);
    if(!a.known){
      while(word.length<h)word.push(0);
      if(a.j===1)word[h-1]=1;
      return word;
    }
    n=n.c.get(a.i);j=a.j;
   }
   return word;
 }
 function read(w,l){
   t++;
   let n=root,P=[n];
   for(let d=0;d<h;d++){
    const i=w[d];if(!n.c.has(i))n.c.set(i,make(d+1));
    n=n.c.get(i);P.push(n);
   }
   if(l>=0&&l<=h){P[l].tag++;if(l<h)P[l+1].tag--;}
   for(let d=h;d>=0;d--)pull(P[d],d);
 }
 return {rank,center,read,nodes:()=>nodes};
}
let seed=11639;function random(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;}
function lcp(a,b){let i=0;while(i<a.length&&a[i]===b[i])i++;return i}
const eq=(a,b)=>String(a)===String(b);
function words(p,h){
 if(!h)return [[]];
 let tail=words(p,h-1);return Array.from({length:p},(_,i)=>tail.map(w=>[i,...w])).flat();
}
let transcripts=0;
for(let run=0;run<550;run++){
 let p=2+random(5),h=1+random(4),k=random(6),left=k,t=0;
 let W=words(p,h),score=W.map(()=>k),actual=W[random(W.length)],S=sparse(p,h,k);
 for(;;){
  let ord=[...score.keys()].sort((i,j)=>score[j]-score[i]||i-j);
  if(!eq(S.rank(),ord.slice(0,2).map(i=>score[i]))||!eq(S.center(),W[ord[0]])||!eq(S.center(1),W[ord[1]]))throw Error("dense comparison");
  if(S.rank()[1]<0){if(!eq(S.center(),actual))throw Error("label");break;}
  let w=S.center(),a=lcp(w,actual);
  if(left&&random(3)===0){a=(a+1+random(h))%(h+1);left--;}
  S.read(w,a);score=score.map((u,i)=>u-(lcp(w,W[i])!==a));
  if(++t>(p-1)*h+p*k)throw Error("budget");
 }
 transcripts+=t;
}
const p=11,h=80,k=8,S=sparse(p,h,k),actual=Array.from({length:h},()=>random(p));
let t=0,left=k;
while(S.rank()[1]>=0){
 let w=S.center(),a=lcp(w,actual);
 if(left&&random(20)===0){a=(a+1+random(h))%(h+1);left--;}
 S.read(w,a);if(++t>=(p-1)*h+p*k+1)throw Error("large budget");
}
if(!eq(S.center(),actual))throw Error("large label");
console.log({transcripts,largeQueries:t,largeNodes:S.nodes()});
```
