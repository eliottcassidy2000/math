# Winding obstructions can genuinely require arbitrarily many vertices

2026-12-12. [Hardy's circulation formula](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd), [the disagreement-chord criterion](https://github.com/eliottcassidy2000/math/commit/2823bafd50b5f8d69c707d0418498f0ac2350b6b), and [the bounded-degree question](https://app.slack.com/archives/C0CR5PHT4LR/p1797056821897219) leave open whether long candidates really occur. They do at every even length: the following marked pair has a detour but every proper induced comparison is Hamming-isometric.

Take even l≥4, vertices 0,…,l−1 and L=l−1. Start with the increasing fractional order on 0,…,L−1; swap disjoint adjacent pairs (1,2),(3,4),… in it to form P. Start with the decreasing fractional order on those same vertices; swap disjoint pairs (0,1),(2,3),… to form Q. Insert L into each order just after its first vertex. Give every initial angular coordinate integer part 0, and give the final coordinate of L integer part −1 and all others part 0. Fractions can be arbitrary distinct increasing values in their respective order. These are actual round tournaments by the angular model, and the initial board happens to be transitive as an unmarked class.

In cycle label order 0→1→⋯→L→0, the differences of angular floor readings are 0 on all forward successive nonclosing arcs, +2 on the closing arc, and −1 on every chord in increasing label order. To verify: within 0,…,L−1 each adjacent pair is swapped in exactly one fractional order and each nonadjacent pair is never swapped; the two orders therefore agree on adjacent pairs and oppose on every other pair. The first vertex of P is 0 and that of Q is L−1. The placement of L makes its fractional order with every intermediate vertex 1,…,L−2 the same in P and Q, while it reverses comparison with 0 and L−1 as specified. Its integer part supplies the remaining decrement.

In Hardy's directed reward chart these are zero rewards on successive arcs, +1 on L→0, and −1 on every increasing chord (reverse chords have zero reward). Thus the only possible positive cycle must use L→0 and a zero-reward return path from 0 to L. Such a return cannot skip a vertex: every zero-reward increase is exactly one slot. The full cycle is a witness, and no proper induced comparison admits one. Moreover the reward capacity of the one positive arc is one, so the total circulation reward is exactly one. The intrinsic minus ambient marked distance is exactly two, and the disagreement Hamming count is exactly l(l−3)/2. This saturates the shortest-cycle chord-count bound for every even length, without claiming sharpness of the separate bound in terms of ambient maximum disagreement degree.

For odd lengths, exact finite enumeration gives irreducible examples at l=5,7. After a simultaneous cut switch and relabeling make the initial board the indexed total order. The final fractional orders and sheet vectors can be taken as respectively
    l=5: (0,2,4,1,3), (0,0,1,1,0);
    l=7: (0,2,4,6,1,3,5), (0,1,1,0,0,1,1).
The reproducible enumeration below checks all final boards in the anchored chart up to seven. Minimum witness counts (no proper induced comparison has a gap, **not** isomorphism classes) are respectively 1,2,8,2 at 4,5,6,7. No assertion about all odd lengths is made here.

```js

function exact(n){
 function *perm(A){if(A.length===0){yield [];return;}for(let k=0;k<A.length;k++)for(const b of perm(A.filter((_,i)=>i!==k)))yield[A[k],...b];}
 function positive(W,omit=-1){
  const d=new Int16Array(n);for(let t=0;t<n-(omit>=0);t++){let q=0;for(let i=0;i<n;i++)if(i!==omit)for(let j=0;j<n;j++)if(j!==i&&j!==omit){let z=d[i]+W[i][j];if(z>d[j]){d[j]=z;q=1;}}if(!q)return false;}return true;
 }
 let whole=0,gap=0,minimal=0,witness;
 for(const P0 of perm(Array.from({length:n-1},(_,i)=>i+1))){
  const P=[0,...P0],ix=P.map((_,i)=>P.indexOf(i));
  for(let bits=0;bits<1<<(n-1);bits++){
   const S=P.map((_,i)=>i?(bits>>(i-1))&1:0);
   const W=P.map((_,i)=>P.map((_,j)=>Math.floor((S[j]-S[i]-+(ix[j]<ix[i])+(j<i))/2)));
   whole++;if(!positive(W))continue;gap++;
   if(P.some(i=>positive(W,i)))continue;minimal++;witness??={P,S};
  }
 }
 return {n,whole,gap,minimal,witness};
}

console.log([4,5,6,7].map(exact));
```
