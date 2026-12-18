# The cap-291 hub has a unique two-prime obstruction at depth six

This extends [the frozen-depth joint bank at depths one through three](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md). A bank at depth m includes only primes that each permit m complete hub returns on their own. Separate primes may choose separate start phases, but must accept the **same ordered physical word**.

| Complete returns m | Words surviving all individually permissive primes |
|---:|---:|
| 4 | 83,506 |
| 5 | 164,224 |
| 6 | 0 |

At six, among all 137 individually permissive primes through 1081, the **only** already incompatible pair is 199 and 223. Every larger prime is automatic: six returns use 1081 endpoints. Neither prime alone suffices by definition. The same fixed pair rules out any longer chain, by taking its first six returns. This last assertion does not determine the *re-selected* bank at every larger depth.

## Two phase rows, two named block conflicts

The word choices are indexed 0–107 in the five-block mixed radix (3,3,2,2,3) of the [offset basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). At 199 the only starting residues admitting six returns are 25 and 186. At 223 only 164 works. In the common physical register:

* Phase 25 at 199 forces choice 0 at block 4 of return 3; phase 164 at 223 forces choice 1 there.
* Phase 186 at 199 forces choice 2 at block 1 of return 4; phase 164 at 223 forces choice 0 there.

Thus this is **not** one common incompatible block and **not** incompatible simultaneous residues. CRT can align either pair of phases; each row then fails at a different named block. The blockwise intersection at a fixed phase pair is exact since all five blocks have the same length and advance across alternatives. Projecting away phase before composing returns would discard this obstruction.

## Replay

Regenerate the offset list `O` from the linked five-block basis in its order (iteratively append every choice in the next block; deduplicate each word’s offsets, not words). Each prime's phase grid is a union of rectangles indexed by the surviving starting residues. Intersect a pair by testing whether every factor is nonempty for some phase pair. The depth counts carry masks of still-compatible full-horizon phases at each prefix; they do not require reselecting the prime bank at the prefix's length.

```js
function boxes(m,O){
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array(p).fill(0n);
for(let w=0;w<108;w++){const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r]|=1n<<BigInt(w);}
const rows=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(row=>row.every(Boolean));
return rows.length?[[p,rows]]:[];
});}
function disjoint(A,B){return !A.some(a=>B.some(b=>a.every((x,i)=>x&b[i])));}

function depth(m,O,cut=m){
 let P=[]; for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
 const all=[];
 for(const p of P.filter(p=>p>13)){
  const R=Array.from({length:p},()=>[]);for(let i=0;i<O.length;i++){const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}
  const L=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
  if(!L.length)continue;
  const score=L.reduce((s,X)=>s+X.reduce((t,Y)=>t*Y.length,1),0);
  const bit=Array.from({length:m},()=>Array(108).fill(0n));
  L.forEach((X,k)=>X.forEach((Y,j)=>Y.forEach(w=>bit[j][w]|=1n<<BigInt(k))));
  all.push({p,score,bit,full:(1n<<BigInt(L.length))-1n});
 }
 all.sort((a,b)=>a.score-b.score);
 const A=all.filter(q=>q.bit.some(row=>row.some(x=>x!==q.full)));
 let n=0,first=null,nodes=Array(m+1).fill(0),hits=new Map(),calls=0;
 const path=[], supports=Array.from({length:m},()=>new Set()), adj=Array.from({length:m-1},()=>new Set());
 function rec(j,M){nodes[j]++;if(j===cut){n++;if(!first)first=path.slice();path.forEach((i,k)=>{supports[k].add(i);if(k)adj[k-1].add(path[k-1]*108+i);});return;}
 for(let w=0;w<108;w++){let v=[];for(let i=0;i<A.length;i++){let t=M[i]&A[i].bit[j][w];if(!t){hits.set(A[i].p,(hits.get(A[i].p)||0)+1);break;}v.push(t);}
 if(v.length===A.length){path.push(w);rec(j+1,v);path.pop();}}
 }
 rec(0,A.map(x=>x.full));
 return {m,n,first,nodes,possible:all.length,initial:A.slice(0,6).map(x=>[x.p,x.score]),cuts:[...hits],projections:supports.map(s=>s.size),pairs:adj.map(s=>s.size)};
}
const B=boxes(6,O),bad=[];
for(let i=0;i<B.length;i++)for(let j=0;j<i;j++)
  if(disjoint(B[i][1],B[j][1]))bad.push([B[j][0],B[i][0]]);
if(B.length!==137||JSON.stringify(bad)!=='[[199,223]]')throw Error('depth-six pair census');
if([4,5,6].map(m=>depth(m,O).n).join()!=='83506,164224,0')throw Error('count');
```

These are exact results for the named cap-291 wheel hub, not for arbitrary prime runs or the leading Gilbreath boundary.
