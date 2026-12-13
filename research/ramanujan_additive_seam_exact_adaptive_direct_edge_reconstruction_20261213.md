# Exact adaptive direct-edge reconstruction of a single seam edit

On q=2^n named rows, a known optimal mask has fiber direction K of dimension k=n−3. The concealed mask is either that optimum or a single edit of a promised type, and each query reads one named edge. The sharp deterministic worst-case **full reconstruction** budgets, including identifying the edited row and its covector, are:
```
second-cost type (d|K not zero):  q(n−3)/2 + 4;
third-cost type (0 ≠ d∈K⊥):      3q/2 + 1.
```
More generally replace 3 by b=n−k and 4 by b+1 for b≥1, k≥2. This is the direct edge oracle with a known baseline and the unchanged mask in the promise, not the scalar half-cost oracle or its expected-cost problem. For comparison, [the scalar-value adaptive half scan](https://github.com/eliottcassidy2000/math/commit/70d20562ab8d628ca74dccff9cb2871dbc6bed96) concerns a different response, and can infer the edited row from an ordinary negative read.

## Upper bounds: complete only the two incident probe stars

Use the [optimal detection bank](https://github.com/eliottcassidy2000/math/blob/1c29d647425ef6b2bff51c03de940417ab81ed54/research/ramanujan_additive_seam_direct_edge_detection_banks_20261213.md): for the second type take all edges along a basis of K; for the third type take all edges along chosen lifts of a quotient basis. The bank sizes are L=qk/2 and L'=qb/2 respectively. Probe it until the first positive response. The edited row is then one of the two endpoints. Read only the remaining bank edges incident to either endpoint. Two positive edges identify the shared vertex. If there is just the first positive edge, either endpoint is still possible and its basis evaluation vector has exactly that coordinate active.

One additional probe identifies the endpoint in the singleton case. For the second type, add a different K basis direction (known to return zero if incident to the correct row) to the active direction, and probe that sum at one candidate. For the third type, add any nonzero vector of K to the active lift. In either case the new direction remains active and the new edge does not contain the other candidate. The third-type evaluations already determine the covector since it annihilates K; the second type then reads b independent quotient lifts at the known row. Unchanged inputs require no extra probes. This proves L+b+1 and L'+1.

## Lower bound: the last edge of the unique unchanged transcript

For the third type the unchanged transcript needs at least L' queries. If it uses L'+1 already there is nothing to prove. At exactly L' the query graph is b-regular with independent projected incident directions at all vertices. At the last queried edge, either endpoint can select the unique nonzero projected covector making just that edge positive. Those two masks have the same transcript through the last query. One more is necessary.

For the second type, suppose all transcripts were at most L+b. On the unchanged path let j=L+e be the first time its query bank can detect all cheap edits; detection means the incident spans S_v all contain K. Then 0≤e≤b. Let R_v be the rank of the image of S_v in V/K. The degree sum is 2j, hence Σ_v R_v≤2e, since each degree is at least k+R_v. The last edge must repair a span not containing K at some endpoint v. Its direction, call it a, increases the span at v by one. There are exactly 2^(b−R_v) covectors vanishing on the former span and taking value 1 on a. All are cheap: some vector of K lies in the newly added coset and hence also evaluates to 1. They all generate the same transcript of j−1 unchanged replies followed by one positive reply. At most b−e bits remain, so R_v≥e.

There must be at least R_v different transverse neighbors of v, each with positive quotient rank, giving Σ R≥2R_v. Consequently R_v=e and equality holds throughout: v has e independent quotient directions, its e neighbors each have rank one, and all other vertices have rank zero. No edges between these neighbors can be transverse: the sum of two distinct independent quotient directions would contradict their rank-one spans. Thus the transverse query graph is just one star with e edges, every vertex has precisely k internal edges, and those internal directions span K. The last probe cannot be transverse, since removing it would leave all those internal spanning sets intact. It is internal, and removing it makes **both** endpoints deficient: neither has a nonzero linear dependency among its transverse directions that could replace a missing internal basis direction. The second endpoint therefore gives at least one additional mask with the same positive transcript. The first endpoint already supplies 2^(b−e) possibilities, exhausting what the remaining b−e binary answers can discriminate. This contradiction proves L+b+1.

All counts are for a fixed known optimal partition, so this argument does not offer a reconstruction guarantee when the optimal baseline has to be learned. The local rank bookkeeping is related to the archived [marked tiling coset law](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md) only at the level of retaining the kernel and quotient separately; the tiling reflection defect is a different object.

## Exhaustive observer replay

For small dimensions the following enumerates every legal one-row edit mask and solves the unrestricted adaptive binary decision problem exactly. This checks the observer theorem independently of whether those dimensions are in the sharp-cost regime.

```js

const par=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
function exact(n,k,cheap){
 const q=1<<n, edits=[[0,0]], Ks=(1<<k)-1;
 for(let v=0;v<q;v++)for(let d=1;d<q;d++)if(!!(d&Ks)===cheap)edits.push([v,d]);
 const test=[];
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++){
  let S=0n;
  for(let j=1;j<edits.length;j++){const [v,d]=edits[j];if((v===a||v===b)&&par(d&(a^b)))S|=1n<<BigInt(j);}
  if(S&&!test.includes(S))test.push(S);
 }
 const start=(1n<<BigInt(edits.length))-1n, cache=new Map();
 const pop=s=>{let z=0;for(;s;s&=s-1n)z++;return z;};
 function win(R,d){
  if((R&(R-1n))===0n)return true;
  if(!d||pop(R)>2**d)return false;
  const id=R*32n+BigInt(d);if(cache.has(id))return cache.get(id);
  let ans=false;
  const A=[];
  for(const S of test){const v=R&S;if(v&&v!==R)A.push([v,R^v,Math.abs(pop(v)-pop(R^v))]);}
  A.sort((x,y)=>x[2]-y[2]);
  for(const [v,w] of A)if(win(v,d-1)&&win(w,d-1)){ans=true;break;}
  cache.set(id,ans);return ans;
 }
 const expect=cheap?q*k/2+(n-k)+1:q*(n-k)/2+1;
 if(win(start,expect-1)||!win(start,expect))throw Error([n,k,cheap,expect]);
 return [n,k,cheap,expect,cache.size];
}
console.log([exact(3,2,false),exact(3,2,true),exact(3,1,false)]);

```
