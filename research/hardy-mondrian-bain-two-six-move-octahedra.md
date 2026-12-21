# The six Bain offsets have two shapes, both octahedral

In [Cauchy's optimum-distortion FCC–BCC chart](https://github.com/eliottcassidy2000/math/blob/5849343273ad070ca3f2cd032cf4fd6dff1a1554/research/cauchy-mondrian-fcc-bcc-optimal-affine-six-translations.md), put P equal to the affinely recharted truncated octahedron and R equal to the FCC Voronoi cell. A placement t has the offset bank consisting of all u in FCC such that u−t is in the interior of P+R. Cauchy proved its minimum size is six, by exact arrangement enumeration.

The full set of size-six banks has **two shapes** up to common lattice translations, sign changes and swapping x and y (the symmetries preserving the long axis of the chart). The table gives an actual placement for each.

| Placement | Six offsets | Squared pair distances, with multiplicities |
|---|---|---|
| (1/2,1/2,3/4) | (0,0,0), (0,0,2), (0,1,1), (1,0,1), (1,1,0), (1,1,2) | 2×11, 4×2, 6×2 |
| (1,1,1) | (1,1,1)±e_i, i=1,2,3 | 2×12, 4×3 |

In both cases the offsets form three independent opposite pairs about their centroid, so their convex hull is an octahedron. The second is regular; in the first the three opposite chords have squared lengths 6,6,2. In each case differences generate the entire FCC lattice: each contains a triple of basepoint differences of determinant ±2 (for the first take basepoint 0 and (0,1,1),(1,0,1),(1,1,0); for the second take basepoint (0,1,1) and (1,0,1),(1,1,0),(1,1,2)). Thus the six shifts do not secretly live in a proper lattice coset.

The regular bank does not require an isolated placement: in the closed period parallelepiped 0≤a,b,c≤1, t=(a+b,a+c,b+c), its exact locus there is t=(1,1,z), 1/4≤z≤7/4.

## Exact coverage and replay

For any minimal placement choose a vertex of the closure of its minimal arrangement face. No new strict overlap can appear at that vertex. Since the global minimum is six, none can disappear either. Hence every minimal bank occurs at an enumerated vertex, even if it is realized by nonvertex placements. Conversely every bank counted at a vertex is realized.

Re-run the linked exact replay with these additions. Declare `const six=[];` before the independent-triple loops. Immediately after `const cover=hits(x,d), n=cover.length;` (or after the statement containing it), append `if(n===6)six.push({x,d,u:cover});`. The normalization below yields the two displayed classes with counts 38 and 7, respectively, among 45 arrangement vertices. Without reflections/swapping there are three translation classes (counts 16, 22, 7).

```js
const sort = a => a.slice().sort((x,y)=>x[0]-y[0]||x[1]-y[1]||x[2]-y[2]);
function key(bank, sym) {
 const all=[];
 for(let s=0;s<=(sym?1:0);s++) for(let m=0;m<(sym?8:1);m++){
  const w=sort(bank.map(([x,y,z])=>(s?[y,x,z]:[x,y,z])
    .map((v,i)=>m>>i&1?-v:v)));
  all.push(JSON.stringify(w.map(p=>p.map((v,i)=>v-w[0][i]))));
 }
 return all.sort()[0];
}
for(const sym of [false,true]){
 const counts=new Map();
 for(const {u} of six){const k=key(u,sym);counts.set(k,(counts.get(k)??0)+1);}
 console.log([...counts]);
}
```

All seven regular-bank vertices use the same absolute offset set in the period box, and their arrangement coordinates x=8(a,b,c) are (j,8−j,8−j), j=1,…,7. Because the entire bank at a regular-bank placement persists to every vertex of its minimal face, that placement is in the convex hull of those seven vertices. On their line the nonconstant arrangement plane restrictions cut the candidate interval only at z=1/4,1/2,3/4,1,5/4,3/2,7/4; insert x=(8−4z,4z,4z) into the normalized plane list to check this. Testing the seven endpoints and six intervening midpoints in `hits` (use x numerator (16−s,s,s), denominator 2, s=2,…,14) gives the same six offsets throughout.

## Tetrahedral dictionary

The octahedron's graph is K_(2,2,2), also the line graph of K₄: the six vertices are the six tournament arc slots, and the three opposite pairs are the three pairs of disjoint K₄ edges. It retains the opposing-edge pairing but not the orientation of any arc. The metric distinguishes the two offset banks even though this paired combinatorics and the full difference lattice agree. This is a result about the optimally recharted solid cells and common-lattice translations, not about the undeformed FCC/BCC minimum, Fermat primes, or Petersen curvature.
