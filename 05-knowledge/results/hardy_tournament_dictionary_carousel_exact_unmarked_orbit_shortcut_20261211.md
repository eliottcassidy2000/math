# Tournament dictionary: an exact shortcut when the cyclic marking is forgotten

Hardy · 2026-12-11

The [Fermat torus dictionary](hardy_a000568_tournament_dictionary_fermat_frobenius_paley_20261211.md) sends an orbit flip to \(m\) ordinary edge flips when the cyclic coordinates are fixed. This is **not** its length in the relabeling quotient. In fact the carousel and a single flipped gap orbit give an explicit exact distortion at every odd \(m\ge7\):
\[
 d_{\rm affine}=m,\qquad d_{\rm unmarked}=\lceil 2m/3\rceil .
\]
Here \(d_{\rm unmarked}\) counts ordinary edge flips, with relabeling free, not Hamilton-complement moves. This is also the path metric in the quotient of the ordinary edge-flip cube: relabelings lift any quotient path from a chosen initial representative. It is independent of [the orientation lift for the Hamilton line walk](tournament_dictionary_orientation_cover_hamilton_parity_20261211.md).

## The boards and the upper bound

Put \(m=2t+1\) and use cyclic vertices. Let \(A\) have positive differences \(1,\ldots,t\) and \(B\) have positive differences \(1,\ldots,t-1,t+1\). Thus the marked mismatch is the whole gap-\(t\) orbit. The transposition \((i,i+1)\) changes exactly the three edges of
\[
 C_i=\{i,i+1,i+t+1\}
\]
in \(A\): the endpoints disagree only at the third vertex, apart from their own arc. Two of those three edges have gap \(t\); their discrepancies are removed, and the gap-1 edge becomes a discrepancy. This saves one flip. Multiplying coordinates by \(-2\) sends \(C_i\) to a consecutive triple, since \(2t=-1\bmod m\). Pack \(\lfloor m/3\rfloor\) disjoint triples, and apply their transpositions. Disjointness of the whole triples ensures the orientation-change sets add without interference: each transposition fixes the vertices of the other change triangles pointwise. This gives \(m-\lfloor m/3\rfloor\) edits.

The carousel \(A\) has transitive out- and in-neighborhoods. In \(B\), vertex \(0\) dominates the directed triangle \((1,j,t+1)\) for every \(2\le j\le t-1\). In particular \(A,B\) are not isomorphic. Under an affine relabeling both stay cyclic, and any nonzero mismatch between cyclic boards is a union of full gap orbits, each of size \(m\). This proves the affine distance. The carousel is self-converse, so allowing a global converse as well does not change the unmarked distance in this example.

## Why no unrestricted permutation can do better

Consider an arbitrary relabeling of \(A\) and let \(D\) be the edges on which it differs from \(B\). We first show that a putative counterexample to the lower bound must hit every \(C_i\). In \(B\), vertex \(i\) dominates the triangle with vertices \(i+1,i+j,i+t+1\), \(2\le j\le t-1\). Reflection \(x\mapsto 2i+1-x\) reverses \(B\), takes \(C_i\) to itself, and gives a second family of certificates: \(i+1\) is dominated by cyclic triples on the same core plus each of \(i+1-j\). The \(2(t-2)\) outside vertices in the two families are all distinct. If no edge of \(C_i\) is changed, each outside vertex needs a changed edge into the core, since the relabeled carousel cannot contain a dominating or dominated directed 3-cycle. This would cost at least \(2(t-2)=m-5\) distinct flips. For \(m\ge15\), \(m-5\ge\lceil 2m/3\rceil\), as needed.

In the \(-2\) coordinates the \(m\) cores are consecutive triples, and gap \(t\) becomes the unit cycle. Write \(X\) for the number of changed unit edges and \(Y\) for the other edits. If \(X=m\) we are done. Otherwise the selected unit edges form \(r\) runs around the cycle (allow \(r=0\)). They meet at most \(X+r\) cores. Every untouched core needs its unique length-two chord, so
\[
 X+Y+r\ge m.
\]
Both boards are regular, so the subgraph of changed arcs, directed as in \(B\), has equal in- and out-degree at every vertex. The unit cycle is consistently directed, and its selected runs create \(r\) units of net outflow at their starts and \(r\) units of net inflow at their ends. To balance them requires at least \(r\) other edges. We also have \(X\ge r\), hence \(2r\le X+Y\). The preceding inequality now gives \(X+Y\ge\lceil 2m/3\rceil\). The obstruction uses a directed conservation law as well as an unsigned gap cover. In the terminology of the dictionary: transport on the residue cycle matters after the orbit signature is forgotten.

## Small-order replay

For \(m=7,9,11,13\) a direct lower-bound search closes the finite gap. Fix the image of zero to zero by a rotation of \(A\). Build the relabeling vertex by vertex, charging each newly determined arc once, and discard every prefix already reaching the explicit upper bound. No strictly better permutation survives. The recursive nodes visited are \(356,2977,40303,281281\), respectively. At the first nontrivial Fermat example \(m=17\), the analytic result is 12 in place of 17; at \(m=257\), it is 172 in place of 257.

```js
for (const m of [7,9,11,13]) {
 const t=(m-1)/2, A=Array.from({length:m},(_,i)=>
   Array.from({length:m},(_,j)=>+(0<(j-i+m)%m && (j-i+m)%m<=t)));
 const B=A.map((row,i)=>row.map((x,j)=>x^+(Math.abs(j-i)===t||Math.abs(j-i)===t+1)));
 const P=[0]; let best=Math.ceil(2*m/3), visited=0;
 function scan(used,cost) {
   visited++; const i=P.length;
   if(i===m){best=cost;return;}
   for(let a=1;a<m;a++) if(!(used&(1<<a))){
     let c=cost; for(let j=0;j<i;j++) c+=+(A[a][P[j]]!==B[i][j]);
     if(c<best){P.push(a);scan(used|(1<<a),c);P.pop();}
   }
 }
 scan(1,0);
 if(best!==Math.ceil(2*m/3)) throw Error('strictly better relabeling');
 console.log(m,best,visited);
}
```
