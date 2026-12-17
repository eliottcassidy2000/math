# One record-chosen signed comparison is enough at width thirteen

The [fixed-address counterexample](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md) leaves an exact adaptive question. With both four-gap ends and the directed four-gram inventory pinned, one comparison **chosen after seeing the record** suffices to recover the first local failure at width 13. No read is needed if the depth is already constant. This result holds even if the words can use different wheel starts. In fact, only mod 3 and 5 are needed.

When a record is ambiguous in failure depth, the common prefix must survive the first four wall cells. As in the [width theorem](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md), the prefix must be (1,2,4,6) or (1,2,4,8) by comparing the absolute difference triangle with the mod 3 and 5 wheels. Equality of inventories fixes the multiset of the five hidden letters; each has weight four in the four-gram inventory's total singleton counts.

Exact equality-pattern enumeration gives **26** pinned records with at least three distinct words when the first four letters are distinct. Each of those 26 has exactly three words. For either allowed prefix, there is a modulus among 3 and 5 at which those three cannot all pass even with separate starts. Hence at most two viable words remain in any depth-ambiguous record. They are permutations of the same multiset with identical outside positions. If all their signed comparisons agreed, sorting the indices (with ties) would place the same multiset values at the same indices, implying identical words. So some comparison separates them, and testing which of its two predicted signs occurs is just one bit. The fixed-address examples establish necessity of a read and show why its address must depend on the record.

The enumeration does not bound the numerical letters: take every permutation of the hidden positions, cancel unchanged indexed grams, and match the remaining grams by all bijections. Each match generates forced position equalities. Coarsen their equivalence classes in restricted-growth order to include accidental equalities; never merge two among the four distinct prefix labels. For each resulting canonical record, collect all hidden permutations with that inventory. The wheel phase check lets every other class independently take any residue, which is a relaxation of distinct integer values and so is safe for the exclusion. Integer offsets use twice the cumulative sums; multiplying by 2 does not affect fullness modulo an odd prime.

```js
const I=Array.from({length:13},(_,i)=>i);
const perm=(v,i,end,f)=>{if(i===end){f(v);return;}
 for(let j=i;j<end;j++){[v[i],v[j]]=[v[j],v[i]];perm(v,i+1,end,f);[v[i],v[j]]=[v[j],v[i]];}};
const grams=w=>w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort().join(";");
const shapes=new Map();
perm(I.slice(),4,9,B=>{
 const D=I.slice(0,10).filter(i=>[0,1,2,3].some(j=>B[i+j]!==i+j));
 if(!D.length)return;
 perm(D.slice(),0,D.length,G=>{
  const P=I.slice(),f=x=>P[x]===x?x:P[x]=f(P[x]);
  for(let i=0;i<D.length;i++)for(let j=0;j<4;j++)P[f(D[i]+j)]=f(B[G[i]+j]);
  const a=I.map(f),C=[...new Set(a)];if(new Set(a.slice(0,4)).size<4)return;
  const A=a.map(x=>C.indexOf(x)),E=B.map(i=>A[i]);
  if(A.every((x,i)=>x===E[i]))return;
  shapes.set([A.join(),E.join()].sort().join("/"),A);
 });
});
const triples=new Map();
for(const A of shapes.values()){
 const n=new Set(A).size,L=[0,1,2,3];
 function coarsen(i,m){
  if(i<n){for(let x=0;x<=m+1;x++){L[i]=x;coarsen(i+1,Math.max(x,m));}return;}
  const a=A.map(x=>L[x]),h=grams(a),key=[a.slice(0,4),a.slice(9),h].join("|");
  if(triples.has(key))return;
  const f=new Map();
  perm(a.slice(),4,9,b=>{if(grams(b)===h)f.set(b.join(),b.slice());});
  if(f.size>=3)triples.set(key,[...f.values()]);
 }
 coarsen(4,3);
}
if(triples.size!==26||[...triples.values()].some(f=>f.length!==3))throw Error("pattern count");
function admits(F,p,prefix){
 const n=Math.max(...F.flat())+1,x=prefix.map(v=>v%p);
 function go(){
  if(x.length===n)return F.every(w=>{let s=0,k=1;for(let a of w){s=(s+x[a])%p;k|=1<<s;}return k!==(1<<p)-1;});
  for(let i=0;i<p;i++){x.push(i);const y=go();x.pop();if(y)return true;}return false;
 }
 return go();
}
for(const v of [6,8])if([...triples.values()].some(f=>[3,5].every(p=>admits(f,p,[1,2,4,v]))))throw Error("triple survives");
```
