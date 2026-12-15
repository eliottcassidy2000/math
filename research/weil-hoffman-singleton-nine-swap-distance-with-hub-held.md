# Nine-swap bank graph: diameter three, with 55 farthest banks per bank

Use the [shore frame and exact exchange threshold](https://github.com/eliottcassidy2000/math/blob/5e0515344cdf143bc56b9a7777b02d673345d75b/research/hoffman-singleton-optimum-bank-exchange-and-equiangular-shores_20261215.md) and the [one-orbit theorem](https://github.com/eliottcassidy2000/math/blob/ec2e8761374a9e98f6ebdd1cfa6122d02b24eb2d/research/hoffman-singleton-all-optimal-ferrers-observers-one-orbit.md). An optimum bank is S−{h} for a 25-site oriented shore S and its omitted hub h∈S. A move exchanges *up to nine* queried sites while staying optimum; this includes one-site moves within a shore.

The bank graph has diameter **three**; from any bank the exact distance counts are
```
moves       0     1      2    3
banks       1   524   5720   55
```
Only 25 of the farthest banks are on the complementary shore. Among the other 30, all have distinct adjacent hubs in the physical Hoffman–Singleton graph, and each hub belongs to both shores. There are 20 such farthest banks at shore intersection 15 and 10 at intersection 10. Thus some banks are three moves away even when their completed shores are immediate neighbors. That is information the shore quotient does not preserve.

## Exact move rule and replay

For different shores at radius nine, the bank overlap must be at least 15. The only possibility is |S∩T|=15 and neither omitted hub lies in S∩T. Inside a shore every different bank is adjacent. The established transitivity on optimum banks makes one breadth-first search sufficient. This calculation uses the physical marked banks; it is not the diameter of the quotient graph.

Append this block after the cited shore-frame replay. Its variables A, bit, pop, V have their meanings there (oriented shores, physical singleton masks, cardinality, host adjacency).
```js
{
 const L=A.map(S=>bit.flatMap((b,h)=>S&b?[h]:[]));
 const idx=L.map((a,i)=>new Map(a.map((h,j)=>[h,i*25+j])));
 const adj=A.map((S,i)=>A.flatMap((T,j)=>i!==j&&pop(S&T)===15?[j]:[]));
 const dist=new Int8Array(6300);dist.fill(-1);dist[0]=0;const Q=[0];
 for(let i=0;i<Q.length;i++){
  const u=Q[i],s=u/25|0,h=L[s][u%25],d=dist[u]+1;
  const add=v=>{if(dist[v]===-1){dist[v]=d;Q.push(v)}};
  for(let j=0;j<25;j++)add(s*25+j);
  for(const t of adj[s])if(!(A[t]&bit[h]))for(const k of L[t])
   if(!(A[s]&bit[k]))add(idx[t].get(k));
 }
 const cnt=[0,0,0,0],far={0:0,10:0,15:0};
 for(let j=0;j<6300;j++){
  const d=dist[j],s=j/25|0,k=L[s][j%25],h=L[0][0];
  if(d<0||d>3)throw Error("distance");
  cnt[d]++;
  if(d===3){
   const c=pop(A[0]&A[s]);far[c]++;
   if(c&&(!(A[0]&bit[k])||!(A[s]&bit[h])||!V[h].includes(k)))
      throw Error("marked farthest");
  }
 }
 if(cnt.join()!=="1,524,5720,55"||[far[0],far[10],far[15]].join()!=="25,10,20")
   throw Error("census");
}
```

## Holding the hub fixed changes the threshold

There are 126 banks with any prescribed omitted hub h, one per shore containing h (exactly one from each complementary pair). Two such banks with shore intersection c intersect in c−1 queried sites, so the cross-bank swap distance is 25−c. Hence at radius nine all 126 are isolated. At radius ten adjacency is exactly c=15. This is the complement of the 50-regular anchored shore graph from the source, so it is 75-regular on 126 vertices. Any pair of distinct nonneighbors has a common neighbor since 2·75>126. It is not complete. Thus the marked graph reconnects at radius **ten**, with diameter **two** at that radius. In the unrestricted nine-swap graph those same 125 other banks are already reachable in two moves, by temporarily changing the hub (also checked by the breadth-first replay). This is a concrete distinction between returning to a mark and keeping it fixed at every step. Compare the [partial branch erasure](https://github.com/eliottcassidy2000/math/blob/3b353e02755f0c9f1489b5be429cc05d9cfd356/research/hoffman-singleton-partial-branch-erasure-holonomy.md), where forgetting an intermediate name changes which products are legal, not merely the report syntax.
