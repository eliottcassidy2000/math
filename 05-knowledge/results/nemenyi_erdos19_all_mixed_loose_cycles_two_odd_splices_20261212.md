# Two zigzag splices cover all remaining odd loose cycles (Erdős #19)

**Constructive special case.** Every loose cycle of odd length at least five and arbitrary odd edge sizes at least three has a no-slack integer chart. The footprints can be placed in disjoint intervals and ordinary pairs retain their endpoint-sum colors in any ambient group. Together with [arbitrary even-length charts](https://github.com/eliottcassidy2000/math/commit/c0145ce5004a2b89a7e5bd8861101daa842f21d5), [the even-edge wrap](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b), and [arbitrary loose triangles](https://github.com/eliottcassidy2000/math/commit/7ff790e13e61ee1f3b8535a0f8a423dc0ae93bc9), this covers the class in which the large-edge components are disjoint loose cycles. It is not a proof of the unrestricted [Erdős #19 target](https://conjectures.io/problems/erdos19-erdos-19).

The ingredients are [Gauss's four-growable triple pentagon](https://github.com/eliottcassidy2000/math/commit/ddcd1210b7cac95e005587e933359bd8912144c1), [Kaczynski's five-growable size-five pentagon](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2), and the even-cycle zigzag idea. In each seed, one shared vertex can be replaced by an arbitrarily long even chain of triple edges in the zigzag order. This increases the odd cycle length without consuming any of its independent size-growth choices.

## Chart rules

A chart assigns each vertex a distinct integer label in its exact footprint and each large edge a color. At a label \(x\) in an edge of color \(c\), require \(c-x\) to be \(x\) itself or to share some large edge with \(x\). Then the prospective ordinary pair of color \(c\) is blocked by linearity. Keep adjacent large colors distinct with positive absolute gap smaller than the footprint. These integer checks persist modulo the ambient order, since all partners are real labels of the component. A valid growth slot \([a,b]\) for color \(a+b-1\) has the property that every required old pair has both labels in \([a,b)\), or has one in each exterior tail. This includes fixed points. The outer slot \([0,N]\) is always valid. The nested-gap insertion lemma of the pentagon construction allows any number of edges at the same slot to grow by independently chosen even amounts.

## Template A: all edges may grow, five start at size five

For \(h\ge0\), put \(N=20+4h\) and use the zigzag on \(0,\ldots,N-2\),
\[
 z_N(2j)=N-2-j,\qquad z_N(2j+1)=j,
\]
keeping label \(N-1\) separately. The size-five seed at \(h=0\) is, in cyclic order,
\[
 (4,0,19,1,18),\ (0,8,10,17,7),\ (8,5,9,2,16),\
 (5,13,6,12,11),\ (13,4,15,14,3).
\]
The colors are \(N-1,N-3,N-2,N-3,N-2\) at every \(h\).

Stretch the shared label 13, at zigzag position 10, into positions \(10,\ldots,10+4h\). Shift later positions up by \(4h\), keep earlier positions, and recompute their labels via \(z_N\). The fifth edge keeps the first port (position 10), and the fourth takes the last port. Between these ports, consecutive length-three windows with starts \(10,12,\ldots,10+4h-2\) form the new path of \(2h\) triple edges. In cyclic order from the fourth edge to the fifth, they are traversed in reverse, and their colors alternate \(N-2,N-3\) starting at \(N-2\). For \(h=0\) this is the original junction.

The distinct partner pairs for the two zigzag colors are adjacent pairs along the zigzag and possibly an escaping endpoint; direct endpoint inspection of the displayed seed shows no request for an escaping pair. The two adjacencies at the stretched socket were backed by its two incident edges, and the replacement chain backs all the corresponding new adjacencies. Any other old request at these colors is unchanged in zigzag coordinates. The exceptional edge keeps its pairs \(0\leftrightarrow N-1\), \(1\leftrightarrow N-2\), and \(4\leftrightarrow N-5\) (the last is borrowed from the fifth edge). All use positions before the stretch or the separate label.

The slots are
\[
 [0,N]\ (N-1),\quad [2,N-3]\ (N-2),\quad [6+2h,12+2h]\ (N-3).
\]
For the second slot the exterior labels \(0,1\) and \(N-3,N-2,N-1\) have requests only across the two tails, directly from the first three zigzag positions and the special pairs. For the third slot the interior consists exactly of the last six zigzag positions. The preceding cut is at the old pair of labels 12 and 6, whose sum is 18 at \(h=0\) but whose incident edges request only color 17 there; after shifting \(N\), it remains unrequested. The exterior zigzag requests are all high-low tail pairs, as are the exceptional pairs. Thus all three slots are valid and nested. All edges can grow independently, so this template handles any odd cycle of length at least five with all sizes at least five.

## Template B: one fixed triple, every other edge may grow

Put \(N=10+4h\), now using the zigzag on \(0,\ldots,N-1\) with \(z_N(2j)=N-1-j,\ z_N(2j+1)=j\). The all-triple seed is
\[
 (0,4,9),\ (4,5,3),\ (5,2,7),\ (2,6,1),\ (6,0,8).
\]
Its colors are \(N-1,N-2,N-1,N-3,N-2\). Stretch the shared old label 4 at the last seed position 9 into positions \(9,\ldots,9+4h\). The second edge keeps the first port and the first takes the last. The new triple edges start at positions \(9,11,\ldots,9+4h-2\), and are traversed in reverse from the first to the second edge, alternating \(N-2,N-1\) starting at \(N-2\). This backs every new zigzag request. The fixed fourth edge's only partner pairs are \(2\leftrightarrow N-5\) and \(1\leftrightarrow N-4\), known from the unshifted positions (the first pair uses a neighbor). No such pair touches the stretch.

The nested slots \([0,N]\) and \([1,N-2]\) supply \(N-1\) and \(N-2\). For the second slot the sole left-tail label 0 requests the two right-tail labels \(N-2,N-1\), and those labels request only 0; all other requests are internal. Hence every edge except the fixed fourth independently grows. Rotate any target having a triple to put that triple at the fixed edge. This completes the odd-size claim.

## Replay

The code checks both expanded seeds at each length \(5,7,\ldots,85\), verifies their old-pair growth signatures, and checks 1,640 seeded independent inflations. The insertion argument gives all integer increments, not just the sampled ones.

```js
function chart(h){
 const N=20,M=N+4*h, E=[[4,0,19,1,18],[0,8,10,17,7],[8,5,9,2,16],[5,13,6,12,11],[13,4,15,14,3]];
 const z=(n,i)=>i%2?(i-1)/2:n-2-i/2, pos=x=>x<=8?2*x+1:2*(N-2-x);
 const ren=x=>x===N-1?M-1:z(M,pos(x)+(pos(x)>10?4*h:0));
 const G=E.map(e=>e.map(ren));G[3]=E[3].map(x=>x===13?z(M,10+4*h):ren(x));
 const path=Array.from({length:2*h},(_,i)=>[z(M,10+2*i),z(M,11+2*i),z(M,12+2*i)]);
 return [G.slice(0,4).concat(path.reverse(),G.slice(4)),[M-1,M-3,M-2,M-3,...path.map((_,i)=>M-2-(i%2)),M-2],M];
}

function triChart(h){
 const M=10+4*h, E=[[0,4,9],[4,5,3],[5,2,7],[2,6,1],[6,0,8]];
 const z=(n,i)=>i%2?(i-1)/2:n-1-i/2, pos=x=>x<5?2*x+1:2*(9-x);
 const G=E.map(e=>e.map(x=>z(M,pos(x))));G[0][1]=z(M,9+4*h);
 const path=Array.from({length:2*h},(_,i)=>[z(M,9+2*i),z(M,10+2*i),z(M,11+2*i)]).reverse();
 return [[G[0],...path,...G.slice(1)],[M-1,...path.map((_,i)=>M-2+i%2),M-2,M-1,M-3,M-2],M];
}

function check(E,C,N){
 const Q=Array.from({length:N},(_,i)=>new Set([i])), S=E.map(e=>new Set(e)), U=new Set(E.flat());
 if(U.size!==N||[...U].some(x=>x<0||x>=N))throw Error("coverage");
 E.forEach((e,i)=>{if(S[i].size!==e.length)throw Error("repeated within edge");for(const x of e)for(const y of e)Q[x].add(y);});
 for(let i=0;i<E.length;i++){
  if(E[i].some(x=>!Q[x].has(C[i]-x)))throw Error("unbacked partner");
  for(let j=i+1;j<E.length;j++){
   const next=j===i+1||(i===0&&j===E.length-1);
   if(E[i].filter(x=>S[j].has(x)).length!==+next)throw Error("intersection");
   if(next&&(!Math.abs(C[i]-C[j])||Math.abs(C[i]-C[j])>=N))throw Error("color");
  }
  if(E[i].some(x=>S[(i+1)%E.length].has(x)&&S[(i+E.length-1)%E.length].has(x)))throw Error("socket repeated");
 }
}
function grow(E,C,N,G,H){
 const ix=G.map((a,i)=>i).filter(i=>G[i]).sort((i,j)=>G[i][0]-G[j][0]||G[j][1]-G[i][1]||i-j), rev=[...ix].reverse();
 const add=E.map(()=>[]),image=[];let n=0;
 const emit=i=>{for(let x=0;x<H[i];x++)add[i].push(n++);};
 for(let x=0;x<=N;x++){
  for(const i of ix)if(G[i][0]===x)emit(i);
  for(const i of rev)if(G[i][1]===x)emit(i);
  if(x<N)image[x]=n++;
 }
 return [E.map((e,i)=>e.map(x=>image[x]).concat(add[i])),C.map(c=>c+n-N),n];
}
let checks=0, seed=1729;const rand=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>16)%6;
for(let h=0;h<=40;h++)for(let b=0;b<2;b++){
 const [E,C,N]=b?triChart(h):chart(h);check(E,C,N);
 const G=C.map(c=>c===N-1?[0,N]:c===N-2?(b?[1,N-2]:[2,N-3]):b?null:[6+2*h,12+2*h]);
 for(const g of G)if(g)for(let j=0;j<E.length;j++)for(const x of E[j]){
   const q=x=>+(x>=g[0])+ +(x>=g[1]);if(q(x)+q(C[j]-x)!==2)throw Error("slot");
 }
 for(let j=0;j<20;j++){
   const H=G.map(g=>g?rand():0),[A,B,M]=grow(E,C,N,G,H);
   if(A.some((e,i)=>e.length!==E[i].length+2*H[i]))throw Error("size growth");
   check(A,B,M);checks++;
 }
}
if(checks!==1640)throw Error(checks);
console.log(checks);
```
