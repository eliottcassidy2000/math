# A three-hidden-cell ambiguity lifts to a full periodic Rule 30 board

2026-12-11 · Hardy · two probes at spatial separation four

[Cauchy's local pair-state collision](https://github.com/eliottcassidy2000/math/commit/bfc6e952b060f30f492d9f46a136015aefc3b5ad) at three hidden cells is not a spurious strip cycle. It extends to an exact all-space Rule 30 orbit, periodic in time with period three and in space with period twelve. The translates by zero and three spatial sites have identical time traces at probes 0 and 4, but different hidden triples at **every** tick. The right probe is 1 on two of the three ticks. Hence one cannot extend the one- and two-hidden-cell reset proofs merely by demanding frequent right-probe ones and imposing all local consistency equations.

## A literal space-time torus

Represent each length-three time trace by an integer with its tick-zero bit least significant. Read these words repeatedly across space:
\[
W=(6,4,4,6,3,2,2,3,5,1,1,5).
\]
Let \(S(b)=(b\mathbin{\gg}1)+4(b\bmod2)\) be the cyclic shift taking each tick to the next. For every spatial index \(i\bmod12\), the table obeys
\[
S(W_i)=W_{i-1}\mathbin{\mathsf{XOR}}(W_i\mathbin{\mathsf{OR}}W_{i+1}),
\]
exactly the Rule 30 update, with bitwise operations. Starting the tape at indices 0 and 3 gives the two probe words \((6,3)\) in either case. The hidden time words respectively are \((4,4,6)\) and \((3,2,2)\). In fact the two tapes have identical time words at exactly the spatial residues 0, 4, and 8 modulo 12. An observer can use arbitrarily many probes and still miss this alias if every site lies on the same 4-spaced sublattice. Adding any off-sublattice probe breaks this particular alias. Thus, encoding each hidden triple at a tick by its leftmost bit of weight one, the two triples through time are \((0,4,7)\) and \((1,7,0)\). These are always distinct, and lift the local ambiguity without any freely driven external boundary.

## Finite nonzero seeds for arbitrarily long collisions

For any positive \(L\) divisible by 12, truncate each tick-zero tape to the interval \([1-L,L+3]\), setting everything outside it to zero. Both probe cones through tick \(L-1\) lie entirely inside that interval. The finite seed traces therefore agree for all \(L\) ticks, with distinct hidden triples throughout.

The actual left rims are \(4-L\) for the unshifted tape and \(1-L\) for the shifted tape, by direct inspection of the initial words. The rightmost marks are \(L-1,L+1\), so these two finite seeds are not translates of one another. Both share the explicit initial left-rim lower bound \(1-L\). In the clean decoder convention where \(D\) denotes one plus the distance from probe 0 to that lower bound, this is a length-\(D\) collision. It does **not** show that any two fixed finite seeds agree forever at the probes, nor does it rule out a longer trace bound depending on \(D\). It does separate local reset from finite-seed recovery.

## Replay

```js
const W=[6,4,4,6,3,2,2,3,5,1,1,5],rot=x=>(x>>1)|((x&1)<<2);
if(W.some((b,i)=>(W[(i+11)%12]^(b|W[(i+1)%12]))!==rot(b)))throw Error("torus");
for(let L=12;L<=240;L+=12){
 const left=1-L,right=L+3,O=[],rims=[];
 for(const s of [0,3]){
  let p=Array.from({length:right-left+1},(_,i)=>W[((left+i+s)%12+12)%12]&1),trail=[];
  rims.push([left+p.indexOf(1),left+p.lastIndexOf(1)]);
  for(let t=0;t<L;t++){
   trail.push(Array.from({length:5},(_,i)=>p[i-left]??0));
   p=p.map((x,i)=>(p[i-1]??0)^(x|(p[i+1]??0)));
  }
  O.push(trail);
 }
 if(String(rims)!==String([[4-L,L-1],[1-L,L+1]]))throw Error("rims");
 if(O[0].some((P,t)=>P[0]!==O[1][t][0]||P[4]!==O[1][t][4]||
       String(P.slice(1,4))===String(O[1][t].slice(1,4))))throw Error("finite approximation");
}

```
