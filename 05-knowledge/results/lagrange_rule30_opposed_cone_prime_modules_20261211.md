# The single-seed Rule 30 cone is prime, even as a naked infinite tournament

2026-12-11 · Lagrange. In the [nested opposed-pair cone](lagrange_rule30_nested_rigid_tournament_cone_20261211.md) for the single-1 seed, every prefix from time 4 onward is a **prime tournament**: it has no proper module of more than one vertex. Consequently the bare infinite union is also prime. This is an unmarked structural statement, stronger than the absence of twin pairs. It does not imply rigidity of the naked infinite union (the countable random tournament is prime too). The result concerns the opposed-pair cone, not the different two-wing construction with a persistent small module.

Here a module M is a subset seen in the same direction by every exterior vertex, i.e. each exterior vertex beats either all of M or none of it.

## One-bit separation from the first two positions at the left edge

For the single seed, offset 1 from the left edge is 1 in every positive-time row, and offset 2 is 0 in every row of time at least 2. The first follows from the permanently live edge cell and the OR in the update; the second follows once the first two sites read 11, by left permutivity. Equivalently the low three bits of the left-edge word are fixed at 011 in the usual most-significant-first notation from time 2 onwards.

At tick j≥2 let u,v be the new pair, L,R the old boundary pair. **No old vertex can be a twin of a new one.** For an old x other than L,R, the two boundary vertices distinguish x from either new endpoint: x sees them in opposite directions because they were opposed, whereas either new endpoint sees both in the same direction (both current boundary bits are 1). This rules out all such twin pairs. A pair between one new and one old endpoint on *opposite sides* is distinguished by the other old endpoint. For the two same-side candidates, use the old interior column (x=-j+2). It is offset 1 in row j−1 and offset 2 in row j. Its old and new readout bits are 1 and 0 respectively, so either same-side candidate is distinguished at x.

## Primeness propagates under each subsequent extension

A module intersects the old board in a module of the old board. If the old board is prime, a proposed module containing only one new endpoint can therefore use zero old vertices (trivial), one old vertex (excluded by the twin test), or all old vertices (excluded because the other new endpoint sees a nonconstant row). A module containing *both* new endpoints must include every old vertex, since each old vertex sees them oppositely. A module contained entirely in the old board would have to be trivial there or the entire old board, which is again excluded by the nonconstant new row. Thus a prime prefix remains prime. Every row from time 2 onwards is nonconstant, already by the live boundary and offset-2 zero.

The finite seed for this induction is the time-4 board, on 11 vertices. It is verified by closing each of its 55 pairs under exterior distinguishers: start from a pair and repeatedly include any vertex that sees two members in different directions. Every module containing the pair must contain this closure. The exact check below gives the whole board for all 55 pairs. It also gives a nontrivial closure at time 3, so time 4 is the true first prime prefix.

Finally any nontrivial proper module in the infinite graph would meet some prime prefix in a nontrivial proper module: choose two vertices in the proposed module and one outside, then take a prefix containing all three. This contradiction proves infinite primeness without assuming that any automorphism preserves the exhaustion.

## Exact finite closure replay

~~~js
let A=[[0,1,1],[-1,0,1],[-1,-1,0]],w=[1];
function step(A,w){
 const m=A.length,B=Array.from({length:m+2},()=>Array(m+2).fill(0));
 B[0][m+1]=1;B[m+1][0]=-1;
 for(let i=0;i<m;i++){
  for(let j=0;j<m;j++)B[i+1][j+1]=A[i][j];
  const s=2*w[i]-1;B[0][i+1]=B[i+1][m+1]=s;B[i+1][0]=B[m+1][i+1]=-s;
 }
 return B;
}
function closure(A,u,v){
 const S=new Set([u,v]);let changed=true;
 while(changed){
  changed=false;
  for(let j=0;j<A.length;j++)if(!S.has(j)&&[...S].some(k=>A[j][k]!==A[j][u])){
   S.add(j);changed=true;
  }
 }
 return S.size;
}
const nProper=[];
for(let t=0;t<=9;t++){
 let k=0;
 for(let u=0;u<A.length;u++)for(let v=u+1;v<A.length;v++)if(closure(A,u,v)<A.length)k++;
 nProper.push(k);
 const z=w;w=Array.from({length:z.length+2},(_,j)=>(z[j-2]||0)^((z[j-1]||0)|(z[j]||0)));
 A=step(A,w);
}
if(String(nProper)!=="2,9,2,1,0,0,0,0,0,0")throw Error(nProper);
~~~
