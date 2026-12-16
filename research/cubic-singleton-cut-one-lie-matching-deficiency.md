# One bad physical edge read: cubic singleton cuts are priced by a matching
     
**Promise.** On a nonempty finite simple cubic graph X (disconnected allowed), either every bit is zero or exactly one vertex v is marked. Read a named distinct edge once: its true bit is one iff it meets v. One report may be wrong. Detect a mark. This is a restriction of the arbitrary-cut model to singleton stars, not the adjacent-pair or pooled-parity model.

Write n=|V|, m=|E| and let ν be the maximum matching size. Put b=m−ν. The exact fixed budget is m. The exact adaptive budget is
     
- n+2 if ν=n/2;
- b+1 otherwise.

In particular G disjoint Petersen boards cost 15G fixed or 10G+2 adaptive. Both native five-cycles can be used: their disconnection is harmless for a singleton star. For arbitrary cuts they are not a certificate, and that model costs 11G+1 adaptive. This separates the support promise at G≥2. For a tetrahedral parent-plus-three-child board the budgets are 6G and 4G+2. A triangle or pentagon alone cannot correct one wrong bit, since their singleton signatures have weight two. The operative transition is to three separately readable incident edges, not from cycle length three to five.

## Lower bounds

The fixed bank must see at least three edges at every vertex by distance from zero; hence reads all m. On the all-zero path every vertex must have queried degree at least two. The complement of such a queried set is a matching, so the path length t is at least b.

If t=b and the matching is not perfect, the degree-three vertices of the queried graph are the unmatched vertices. They are independent (an edge between two would enlarge the matching). The final query e thus has a degree-two endpoint. Flipping only that report leaves zero and that endpoint feasible, forcing another query. If t>b the lower bound b+1 already holds.

If a perfect matching exists, b=n. With t=n the zero path is a two-factor and putting the sole positive at its last edge leaves both endpoints needing a third incident read. Those reads are distinct. For t=n+1, unless the last edge joins the only two vertices of queried degree three, the branch with only that last report positive forces one more read. If it does join them, use the penultimate edge f as the first positive instead. If f is disjoint from the last edge, both its ends have degree two in the prefix through f. If f shares an end with the last edge, that end has lost the final incident read and the other has degree two also. Thus two extra reads are needed after the penultimate prefix: n+2. The necessity at each endpoint is literal: follow the subsequent zeros, and until a third incident edge has been read the endpoint's honest response differs from that transcript in at most one place.

## Upper bounds

Take H to be the complement of a maximum matching. Query H on the zero path. In the perfect case H is a two-factor. On the first positive e=uv, finish H and fill both endpoint stars to degree three (at most two edges beyond H). Another positive rules out zero. If the final transcript has only the original positive, an endpoint would have had two unreported positives; any other marked vertex has at least one queried incident edge not equal to e and would already have spent its error allowance on e. Thus decide zero. The same budget recovers the vertex: the endpoint signatures differ by four, and each endpoint signature is at distance at least three from every outside signature. Two different outside vertices cannot have identical queried stars since each has at least two incident queries and the graph is simple. They would have spent their sole lie on e, so their distinct remaining signatures cannot both explain the transcript.

If the maximum matching leaves u unmatched, put its three (necessarily retained) incident edges last in H. A first positive in this star names u and one neighbor, and only the neighbor can need a read outside H. Otherwise neither endpoint is u and they meet at most two edges of the reserved star. Skip one reserved edge disjoint from both endpoints, then fill the endpoint stars. H minus the skipped edge still meets every vertex, which is all the unmarked rivals need once a positive elsewhere has spent their error. This uses at most (b−1)+2 reads. Here only detection is claimed.

### Replay
     
Columns: vertices, edges, matching size, all-zero reads, worst reads, tested mark/lie choices. Tetrahedron (4,6,2,4,6,35), cube (8,12,4,8,10,117), Petersen (10,15,5,10,12,176), two Petersens (20,30,10,20,22,651), three subdivided tetrahedral lobes attached to a central vertex (16,24,7,17,18,425). The last control has singleton-star correction despite bridges, where arbitrary-cut correction is impossible.

```js
function controls(){
const seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const K4=seq(4,i=>seq(i,j=>[j,i])).flat();
const pet=[...seq(5,i=>[i,(i+1)%5]),...seq(5,i=>[5+i,5+(i+2)%5]),...seq(5,i=>[i,i+5])];
const cube=seq(8,i=>[1,2,4].flatMap(a=>i<(i^a)?[[i,i^a]]:[])).flat();
const lobe=seq(3,j=>{const s=1+5*j;return [...K4.filter(([u,v])=>u!==0||v!==1).map(([u,v])=>[s+u,s+v]),[s,s+4],[s+1,s+4],[0,s+4]]}).flat();
const union=(E,n,k)=>seq(k,j=>E.map(([u,v])=>[u+n*j,v+n*j])).flat();
function run(n,E){
 const all=seq(n,()=>[]);E.forEach(([u,v],i)=>{all[u].push(i);all[v].push(i)});
 function match(mask,memo=new Map()){if(!mask)return [];if(memo.has(mask))return memo.get(mask);
   const u=31-Math.clz32(mask&-mask), tail=mask^(1<<u);let best=match(tail,memo);
   for(const i of all[u]){const [a,b]=E[i];const v=a^b^u;if(tail&(1<<v)){const test=match(tail^(1<<v),memo);if(test.length+1>best.length)best=[i,...test];}}
   memo.set(mask,best);return best;
 }
 const M=match((1<<n)-1), H=E.map((_,i)=>i).filter(i=>!M.includes(i));
 const u=all.findIndex(S=>S.every(i=>H.includes(i)));const star=u<0?[]:all[u];
 const order=H.filter(i=>!star.includes(i)).concat(star);
 let worst=0,cases=0;
 for(let h=-1;h<n;h++)for(let ell=-1;ell<E.length;ell++){
   const Q=new Map(), reply=i=>{if(Q.has(i))throw Error("reread");const b=Number(E[i].includes(h))^Number(Q.size===ell);Q.set(i,b);return b;};
   let first=-1;for(const i of order)if(reply(i)){first=i;break;}
   let Hh=-1;
   if(first>=0){
     const ab=E[first];
     const skip=ab.includes(u)?-1:star.find(i=>!E[i].some(v=>ab.includes(v)));
     for(const i of H)if(i!==skip&&!Q.has(i))reply(i);
     for(const v of ab)for(const i of all[v])if(!Q.has(i))reply(i);
     const viable=seq(n+1,i=>i-1).filter(v=>Array.from(Q).filter(([i,b])=>Number(E[i].includes(v))!==b).length<=1);
     if(!viable.length||viable.includes(-1)&&viable.length!==1)throw Error("ambiguous classification"); Hh=viable.includes(-1)?-1:viable[0];
   }
   if((Hh===-1)!==(h===-1))throw Error("wrong");worst=Math.max(worst,Q.size);cases++;
 }
 const predicted=H.length+(u<0?2:1);
 if(worst!==predicted)throw Error("wrong budget");
 return [n,E.length,M.length,H.length,worst,cases];
}
return [run(4,K4),run(8,cube),run(10,pet),run(20,union(pet,10,2)),run(16,lobe)];
}
console.log(controls());
```

## Archive dictionary

- [Arbitrary cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md): bridge-free connectivity becomes minimum degree two only under the singleton promise. 
- [Private-scale bank](https://github.com/eliottcassidy2000/math/commit/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b): reads shared by two rival scales change the all-zero counting obstruction. The graph proof uses pair incidences, not parity of two separately charged reads.
- [Ferrers triangular corner](https://github.com/eliottcassidy2000/math/commit/78ff37abc0ae8dc727c69ccabc9683a8380a8e4c): preserve the exceptional location before paying for a correction. Here a first positive identifies the only two stars needing degree three; elsewhere mere degree one suffices.
- [Dyadic odd-cycle veto](https://github.com/eliottcassidy2000/math/commit/e1ed9f011eb2028550d11baea34): closing a cycle enforces a parity relation, but two incident reports can still mimic one erroneous report. No literal Collatz-table cell realizing this shared comparison is asserted.
