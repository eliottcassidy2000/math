# Seven labeled regular tournament vertices: the optimal adaptive prefix budget

A query gives the direction of one specified arc. All scores are known to equal 3. Among the 2,640 labeled tournaments on seven vertices with this score vector, the optimal worst-case query count is 12 and the optimal uniform mean is 1889/165. Both are attained by one tree. The optimal fixed bank needs 15 reads (unread edges must be a forest, as in the preceding pentagon note).

There are 2,640 candidates by the degree-pruned enumeration below, so a depth-11 binary tree cannot distinguish them. For any binary decision tree with leaf depths d, Kraft gives Σ 2^(-d)≤1. For integer d≥0, d≥13−4096·2^(-d), with equality exactly for d=11,12 (check the increments on each side of this interval). Thus the total depth is at least 13·2640−4096=30224. If all leaf depths lie in {11,12} and the tree is full, Kraft is equality and the leaf histogram must be {11:1456,12:1184}. The replay constructs such a tree using only arc queries.

The construction keeps a candidate list. At depth d<11 with remaining budget 12−d, an admissible child count is between 2^(10−d) and 2^(11−d), because the first allowed terminal depth is 11 and the last is 12. Try legal splits closest to half, with edge index as tiebreak; recursively retain a split exactly when both sides admit continuations. At depth 11 a list of length one is a leaf and length two needs any differing arc. A successful tree at the root therefore certifies both exact optima, not just an information-theoretic guess.

This is already different from the optimal five-vertex method. If all initial queries are devoted to one vertex until its full neighborhood is known, some branch needs five queries to determine its 3-of-6 pattern. To see this, answer so that after each of the first two queried pairs the observed pattern is balanced; after four exactly two wins and two losses remain observed. The completed neighborhood leaves exactly 2640/binom(6,3)=132 regular completions, by symmetry. Seven remaining reads cannot distinguish them (132>128). One must interleave comparisons away from that first vertex before completing its star on some branches. Euler's separate certificate budget can be as low as six for the cyclic class; that presupposes choosing certificates for a tournament already known.

## Standalone exact replay

```js
const assert=b=>{if(!b)throw Error("failure");};
const es=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)es.push([i,j]);
const left=new Int8Array(7).fill(6),score=new Int8Array(7),rows=[];
function gen(k,b){
 if(k===es.length){rows.push(b);return;}
 const [i,j]=es[k];left[i]--;left[j]--;
 for(const bit of [0,1]){
  const [x,y]=bit?[i,j]:[j,i];score[x]++;
  if(score[x]<=3&&score[x]+left[x]>=3&&score[y]<=3&&score[y]+left[y]>=3)
   gen(k+1,b|(bit<<k));
  score[x]--;
 }
 left[i]++;left[j]++;
}
gen(0,0);assert(rows.length===2640 && new Set(rows).size===2640);
const no=new Set();
function build(xs,mask=0,values=0,d=0){
 if(d===11){if(xs.length===1)return {leaf:xs[0]};
  if(xs.length===2){const q=xs[0]^xs[1],b=q&-q;
   return {b,yes:{leaf:xs.find(x=>x&b)},no:{leaf:xs.find(x=>!(x&b))}};}
  return null;
 }
 const lo=2**(10-d),hi=2*lo,key=mask+(1<<21)*values;
 if(xs.length<2*lo||xs.length>2*hi||no.has(key))return null;
 const good=[];
 for(let i=0;i<21;i++){
  const b=1<<i;if(mask&b)continue;
  let c=0;for(const x of xs)c+=+!!(x&b);
  if(c>=lo&&c<=hi&&xs.length-c>=lo&&xs.length-c<=hi)good.push([b,c]);
 }
 good.sort((a,b)=>Math.abs(2*a[1]-xs.length)-Math.abs(2*b[1]-xs.length)||a[0]-b[0]);
 for(const [b,c] of good){
  const y=xs.filter(x=>x&b),n=xs.filter(x=>!(x&b));
  let yes,nn;
  if(c>=n.length){yes=build(y,mask|b,values|b,d+1);if(!yes)continue;nn=build(n,mask|b,values,d+1);}
  else{nn=build(n,mask|b,values,d+1);if(!nn)continue;yes=build(y,mask|b,values|b,d+1);}
  if(yes&&nn)return {b,yes,no:nn};
 }
 no.add(key);return null;
}
const tree=build(rows);assert(tree);
const counts={};
for(const x of rows){let d=0,v=tree,mask=0;
 while(v.leaf===undefined){assert((v.b&mask)===0 && es[Math.log2(v.b)]);mask|=v.b;
  v=x&v.b?v.yes:v.no;d++;}
 assert(v.leaf===x);counts[d]=(counts[d]??0)+1;
}
assert(Object.keys(counts).join()==="11,12"&&counts[11]===1456&&counts[12]===1184);
```
