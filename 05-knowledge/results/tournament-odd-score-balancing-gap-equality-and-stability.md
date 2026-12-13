# Odd tournament balancing: equality has one entirely free interface

For n=2k+1 >= 5, let L be distance to the regular layer by blue/black lines and D the distance by single arc reversals. The [sharp bound](https://github.com/eliottcassidy2000/math/blob/5e0927dd1c3152698f01895a0d9e671b4ab1baa6/research/erdos_sharp_additive_gap_two_tournament_metagraphs_20261213.md) is D−L <= floor(n²/24).

**Equality holds exactly** for boards partitioned into P,M,Q, where |P|=|Q|=a for an integer nearest n/6, M induces a regular tournament, and every arc across the first two interfaces points P→M→Q. All arcs of the P–Q interface, and all arcs internal to P and Q, are free. In particular, both strongly connected and nonstrong extremizers exist.

## The original min cut

The [odd-distance identity](https://github.com/eliottcassidy2000/abstract-structures/blob/150ce566a50088f558b33eef896d948cd57242b1/marked-tournament-projection/score-balancing-single-arc-distance.md) gives D−L=L−F, where F is the max flow of direct transfers from original surplus vertices H to original deficit vertices J. Write s(U)=sum(d−k) on U⊆H and t(V)=sum(k−d) on V⊆J. Both source and sink capacities total L, and arcs H→J have unit capacity. Choose a minimum cut with original donors P on the source side and original receivers Q on the sink side. With e(A,B) denoting number of A→B arcs, the cut formula gives
```
R := D−L = s(P)+t(Q)−L−e(P,Q).
```
Let M be the remainder, p=|P|, q=|Q|, E_P=e(M,P), E_Q=e(Q,M). Sum degrees on the marked blocks to obtain
```
R = p(n−p−2q)/2 − E_P − t(J minus Q),
R = q(n−q−2p)/2 − E_Q − s(H minus P).
```
In particular the entire P–Q interface cancels. Crucially these are degrees of the original board, not a board after transfers.

Assume p<=q (the other case exchanges the identities). With Delta=n²/24−R,
```
(3/2)(p−n/6)^2 + p(q−p) + E_P + t(J minus Q) = Delta.
```
At equality in the integer bound, Delta is 1/24 or 3/8. Since R>0 both block sizes are nonzero. Integrality forces p=q and E_P=t(J minus Q)=0. Now the same parabola appears for the second identity and likewise E_Q=s(H minus P)=0. The parabola takes its integer maximum at the nearest integer(s) to n/6; the half-integer tie occurs when n=3 mod 6. Every vertex of M is balanced, and its outside wins equal p, so M is internally regular.

Conversely, with the claimed orientations every vertex of P has degree at least n−2a>k, and every vertex of Q at most 2a−1<k. M is balanced. The cut taking all P on the source side and Q on the sink side gives R at least s(P)−e(P,Q)=a(n−3a)/2, which is the global upper bound. Orient the free interface entirely P→Q to get a nonstrong extremizer, and entirely Q→P to get a strong one.

The partition is unique, detectable by original score signs. The labelled equality count is the sum, over nearest a, of the multinomial n!/[a!a!(n−2a)!] times the number of labelled regular tournaments on n−2a vertices times 2^(2 binom(a,2)+a²).

## Stability

For Delta<=n²/96, a=min(p,q) and b=max(p,q) obey |a−n/6|<=sqrt(2 Delta/3) and b−a<=12 Delta/n (use a>=n/12). The smaller side’s wrong-interface count plus omitted score mass is <=Delta. The larger side’s corresponding sum is <=Delta+(n/2)(b−a)<=7Delta, since its parabola is at most that far above the smaller side's. Thus the two interfaces with M have at most 8Delta wrong arcs and total absolute deviation from score k on M is also at most 8Delta. There is no bound on the free interface.

## Exhaustive check

Multi-source BFS for n=5,7 independently checks equality on all labelled tournaments, giving 80 and 2016 extremizers respectively. With a=1 at each checked size, exactly half of them are strongly connected (the one free interface bit). The replay’s strong flag is used only at these sizes.

```js
function check(n){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const N=1<<edges.length,k=n>>1,peak=Math.floor(n*n/24);
 const dist=new Int8Array(N).fill(-1),Q=new Int32Array(N);
 const d=new Int8Array(n);const totals=new Int16Array(N);
 function scores(w){d.fill(0);for(let h=0;h<edges.length;h++){let [i,j]=edges[h];d[(w>>h&1)?j:i]++;}}
 let tail=0;for(let w=0;w<N;w++){scores(w);for(const z of d)totals[w]+=Math.max(z-k,0);if(totals[w]===0){dist[w]=0;Q[tail++]=w;}}
 let count=0,strong=0;
 for(let head=0;head<tail;head++){let w=Q[head];for(let h=0;h<edges.length;h++){let v=w^(1<<h);if(dist[v]<0){dist[v]=dist[w]+1;Q[tail++]=v;}}}
 for(let w=0;w<N;w++){
   scores(w);let p=0,q=0,shape=true,some=false;
   for(const z of d){if(z>k)p++;else if(z<k)q++;}
   shape=p===q&&p*(n-3*p)/2===peak;
   if(shape)for(let h=0;h<edges.length;h++){let [i,j]=edges[h];if(w>>h&1)[i,j]=[j,i];const a=d[i],b=d[j];
     if((a===k&&b>k)||(a<k&&b===k)){shape=false;break;}
     if(a<k&&b>k)some=true;
   }
   const eq=dist[w]-totals[w]===peak;
   if(eq!==shape)throw Error("classification mismatch "+w);
   if(eq){count++;strong+=+some;}
 }
 return {n,count,strong};
}
console.log(check(5),check(7));
```
