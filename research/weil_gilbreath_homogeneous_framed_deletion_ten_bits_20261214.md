# Two framed windows correct one deletion in ten Rule 90 bits

On the 18 homogeneous cap-14 mode-2, 59-label shapes, encode the suffix by dropping the oldest half-gap and evolving its 57 parity cells by adjacent XOR. The target is the full shape, including the oldest half-gap. [Euclid's single-window result](https://github.com/eliottcassidy2000/math/blob/a28abac66b9b0f8d6d8c62673bbf1a0a1450be75/research/gilbreath_cap14_homogeneous_noise_deletion_separation_20261214.md) shows that even a full row fails one compacted deletion without a checksum. **Two framed contiguous windows need exactly ten transmitted data bits in total.** No checksum is needed. The packet boundaries and intended lengths are trusted; the missing address is not. Either window can lose one symbol, but not both.

Exactly 278 unordered window pairs attain the minimum. Exactly two of those pairs use a single depth for both windows:

| Depth | First offset and width | Second offset and width |
| ---: | --- | --- |
| 29 | 4, 5 | 18, 5 |
| 37 | 3, 5 | 11, 5 |

A cross-depth example is one cell at depth 0, offset 9, and nine cells at depth 45, offset 1. Repeated or overlapping observations are charged by transmitted length and were allowed in the search; the two same-row witnesses do not overlap.

## The framed criterion and a permanent shift obstruction

For each window W, record two masks on the unordered shape pairs. E(W) marks pairs with equal exact reads; D(W) marks pairs with a common one-deletion descendant. A framed pair U,V succeeds exactly when
```
(E(U) & D(V)) | (D(U) & E(V)) = 0.
```
The shorter packet identifies where the loss occurred, so the other read needs to agree exactly for a collision. This also rules out a clean collision since E is contained in D on each nonempty window. Counting all windows through width 9 is enough to certify the total-width optimum 10.

Allow one deletion in **each** of the windows instead and no lengths or depths can work, even with more windows if each may suffer one deletion. In the pinned enumeration two pairs (5,16) and (11,17) have the first word minus its initial cell equal to the second word minus its terminal cell. Adjacent XOR commutes with that common shift on the overlapping index set. For every depth and every common-address crop, deleting its leftmost cell in one word and its rightmost cell in the other therefore gives identical reads. Independent deletion budgets preserve this ambiguity across every packet; a single shared deletion budget does not.

Three archive mechanisms are distinct: [Golay and error-neighborhood overlap](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) suggests the pair masks; [homogeneous predecessor conditioning](https://github.com/eliottcassidy2000/abstract-structures/blob/e1135a1ab4c3d2be8299e0983a93e41a2ab81250/abstract-concepts/gilbreath-homogeneous-extension-removes-suffix-collisions.md) changes the allowed carrier; and [two-wing packet separation](https://github.com/eliottcassidy2000/math/blob/98cd373e82ea4772d623b3fb30352012e4adfd44/05-knowledge/results/hardy_hamilton_first_contact_lognormal_moments_20261211.md) provides the comparison between separate registered components and a pooled observation. This is finite wheel-admissible shape recovery, not an actual prime strip or a Gilbreath bound.

## Exact replay

Prepend only the prime table and shapes() from the [pinned enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js).

```js
const G=shapes()[59].map(w=>w.slice(2).map((v,i)=>(v-w[i+1])/2));
const must=x=>{if(!x)throw Error('framed deletion certificate')};
let W=G.map(g=>g.map(v=>v&1));must(W.length===18);
for(const [u,v] of [[5,16],[11,17]])must(W[u].slice(1).join()===W[v].slice(0,-1).join());
const IM=Array.from({length:18},()=>[]);let t=1n;
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++,t<<=1n) IM[i][j]=t;
const B=Array.from({length:10},()=>[]);
for(let d=0;W[0].length;d++,W=W.map(a=>a.slice(1).map((x,i)=>x^a[i]))){
 for(let k=1;k<=Math.min(9,W[0].length);k++)for(let j=0;j+k<=W[0].length;j++){
  const V=W.map(v=>v.slice(j,j+k).join(''));
  const H=new Map(),J=new Map();let e=0n,b=0n;
  function add(M,x,i){const a=M.get(x)??[];let r=0n;
   for(const j of a)r|=IM[j][i];a.push(i);M.set(x,a);return r;}
  V.forEach((s,i)=>{e|=add(H,s,i);
   for(const q of new Set(Array.from({length:k},(_,p)=>s.slice(0,p)+s.slice(p+1)))) b|=add(J,q,i);});
  B[k].push({d,j,k,e,b});
 }
}
let count=0,same=[];
for(let width=2;width<=10;width++)for(let k=1;2*k<=width;k++){
 const U=B[k],V=B[width-k];
 for(let i=0;i<U.length;i++)for(let j=k===width-k?i:0;j<V.length;j++){
  const a=U[i],b=V[j];
  if(((a.e&b.b)|(a.b&b.e))!==0n)continue;
  must(width===10);count++;
  if(a.d===b.d)same.push([a.d,a.j,a.k,b.j,b.k]);
 }
}
must(count===278&&JSON.stringify(same)==='[[29,4,5,18,5],[37,3,5,11,5]]');
```
