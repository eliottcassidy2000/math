# Two kinds of 24: a rigid tiling and a square-to-eta identity

## The 24-tile certificate, independently checked

Read the [source coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv) rather than the image. The 16,128 × 13,200 example has 24 integer rectangles of area 8,870,400 each. Exact replay below checks containment, distinct shapes up to rotation, all 48 side lengths distinct, and unique coverage of every one of the 156 cells cut out by all coordinate lines. The rectangle is nonsquare and so is every tile. [Slaughter's report](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) distinguishes the Lean existence certificate from the [upstream computer-assisted exclusion through 23](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md). This run rechecked the existence coordinates, not that exhaustive exclusion or the independent uniqueness premise at 24. The attached 39- and 42-piece diagrams concern square canvases; do not identify them with this rectangular witness.

**24 isn't the symmetry order.** Join tiles only when they share an edge segment of positive length. There are 58 edges, and the degree histogram is 3:2, 4:9, 5:7, 6:5, 9:1. Retain degree as the initial label; at each refinement keep the original label and the multiset of labels of its neighbors. The partition has 5 degree classes, 20 classes after one refinement and 24 singleton classes after two. The completely unweighted contact graph has **trivial automorphism group**, even though there are 24 tiles. This certifies combinatorial rigidity of this drawing, not uniqueness among tilings with the same area.

**Complete affine bad-ratio census.** The primitive canvas is 16,128 × 6,600, with tile area A₀=4,435,200. Its outer sides have gcd exactly 24; that number is another property of this particular certificate, not a group-action explanation. Scale horizontal and vertical sides by a,b>0 respectively. Because widths within an axis are distinct, the only congruences can occur by rotation. With primitive widths w_i and heights A₀/w_i, tiles i,j rotate into each other exactly when b/a=w_i w_j/A₀ (i<j). A tile becomes square when the same equality holds with i=j. Across all positive rational or real aspect dilations there are exactly 240 distinct collision ratios and 24 square ratios; two overlap, so 262 forbidden ratios under both rules. No ratio has more than three collision pairs. The cases b/a=1 and 1/2 give exactly the primitive two pairs and the horizontal-double one pair noted in the source; b/a=2 avoids all the ratios, verifying the pictured construction. This supplies the whole fixed-pattern bad locus, not just the minimum dilation.

Atlas source: [a marked port may recover information lost in a quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/991fc0e3e2bb7a77b25aa6c2660af8f392ec056a/abstract-concepts/rule90-one-neighbor-retains-the-stable-clock.md). Here degree-refinement keeps adjacency instead of only size, and the affine test keeps the named width pairs instead of summing the areas.

## A literal transfer of 24: prime squares → pentagonal numbers → eta

The largest modulus whose entire unit group squares to one is 24, and (Z/24)×≅C₂³. CRT gives the direct product of the units mod 8 and mod 3. To see maximality by divisibility: an odd prime factor above 3 admits a unit whose square is not 1 modulo that prime; 3² fails at 2 and 2⁴ fails at 3. Each counter-residue can be lifted to a unit modulo any other prime-power factors by CRT. In particular every prime p>3 has p²≡1 mod24, and 5²−1=24 makes the common divisor sharp.

More is true than divisibility. Writing p=6k±1 gives (p²−1)/24=k(3k±1)/2, exactly the generalized pentagonal exponents. Euler's pentagonal identity and η(τ)=q^(1/24)∏(1−q^n) then give
```
η(τ) = Σ_{k∈Z} (−1)^k q^((6k+1)^2/24),   q=exp(2πiτ).
```
Here the congruence 24 and the eta denominator 24 are linked by the same square completion. The 24th power yields the weight-12 discriminant Δ; the first q-power and the transformation under τ→τ+1 explain why a factor of 24 is needed to clear the cusp multiplier. See [NIST DLMF §27.14](https://dlmf.nist.gov/27.14) and [§23.18](https://dlmf.nist.gov/23.18). This does not transfer to the minimum number of Mondrian pieces.

## Where else 24 is exact, and what creates it

| Domain | Why 24 appears | What it is not |
|---|---|---|
| Permutation groups, matching and geometry | S₄ has 4!=24 elements, indexing perfect matchings of K₄,₄; rotations of the cube permute its four body diagonals faithfully, giving S₄. PGL₂(F₃) acts faithfully on the four points of the projective line, also giving S₄. | Not the automorphism group of the 24-tile contact graph. |
| Quaternions and finite groups | SL₂(F₃) has 8 choices of nonzero first column and 3 choices of second at determinant 1. It is the Hurwitz unit group, the double cover of the tetrahedral rotation group A₄. [Voight §11.2](https://jvoight.github.io/quat-book.pdf#page=181). | Not S₄: its central −I has no analogue in the center of S₄. |
| Root geometry and packing | D₄ has 24 roots, the vectors with exactly two ±1 coordinates: 4·C(4,2). The 24 Hurwitz units are isometric to the normalized roots: apply (a,b,c,d)↦(a+b,a−b,c+d,c−d)/√2. The same configuration attains the four-dimensional kissing number, proved sharp by [Musin](https://annals.math.princeton.edu/2008/168-1/p01). | The 24-cell's number of vertices is not the order of its whole symmetry group. |
| Modular and algebraic geometry | For a Weierstrass elliptic K3 over P¹, coefficients lie in O(8), O(12); 4A³+27B² lies in O(24). Thus a generic model has 24 simple discriminant zeros and 24 nodal fibers, each of Euler contribution one. [Ascher and Bejleri](https://msp.org/gt/2023/27-5/gt-v27-n5-p05-p.pdf#page=10). | Not a claim that every elliptic K3 has 24 distinct singular fibers. This is a degree with multiplicities. |
| Stable topology and Bernoulli arithmetic | The third stable stem is Z/24; the stable J-image has order the denominator of B₂/4=1/24. Equivalently B₂/4=−ζ(−1)/2. [Adams, On the groups J(X) IV](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Adams-JX4.pdf#page=1). | The shared Bernoulli number is a literal arithmetic bridge, not an identification of the homotopy class with a cusp multiplier. |
| Codes, lattices and finite simple groups | The extended binary Golay code has length 24; it gives a construction of the rank-24 Leech lattice, and its coordinate permutation group is M₂₄. [Johnson-Freyd and Treumann, §1.2](https://academic.oup.com/imrn/article/2020/21/7873/5113498). | The index 24 is the number of coordinates, not the group order. The length-23 Golay Rule 90 clock in the archive is a different carrier. |
| Finite dynamical systems | The [cyclic Rule 90 atlas](https://github.com/eliottcassidy2000/math/blob/b0d0f58d68b3cac5557c45e03ed4ef0ff3837709/research/rule90-one-neighbor-clock-and-first-42-ring-spectrum.md) gives stable period 24 at width 40: 40=8·5, the width-5 period is 3, and lifting along the repeated-root block multiplies this by 8. | At width 24, stable period is 8, not 24. |

**Coincidence, not implication:** none of S₄, quaternion units, K3 discriminant degree, and Golay length is an explanation of the minimum-piece cutoff. The (6k±1)² calculation is a real transfer between two occurrences, and the contact-graph check is a rigorous obstruction to an imagined group symmetry in the tiling.

## Replay with the CSV text as input

```js
function audit(csv) {
 const R=csv.trim().split(/\r?\n/).slice(1).map(l=>l.split(",").map(Number));
 const W=16128,H=13200,A=8870400, sorted=x=>[...new Set(x)].sort((a,b)=>a-b);
 const xs=sorted(R.flatMap(([i,x,y,w,h])=>[x,x+w]));
 const ys=sorted(R.flatMap(([i,x,y,w,h])=>[y,y+h]));
 if(R.length!==24||R.some(([i,x,y,w,h])=>x<0||y<0||w<=0||h<=0||x+w>W||y+h>H||w*h!==A)||
    new Set(R.flatMap(r=>r.slice(3))).size!==48||xs.length!==14||ys.length!==13)
    throw Error("rectangle certificate");
 for(let j=0;j+1<ys.length;j++)for(let i=0;i+1<xs.length;i++)
  if(R.filter(([k,x,y,w,h])=>x<=xs[i]&&xs[i+1]<=x+w&&y<=ys[j]&&ys[j+1]<=y+h).length!==1)
   throw Error("cover");
 const E=R.map(([i,x,y,w,h])=>R.map(([j,u,v,s,t])=>Number(
  ((x+w===u||u+s===x)&&Math.max(y,v)<Math.min(y+h,v+t))||
  ((y+h===v||v+t===y)&&Math.max(x,u)<Math.min(x+w,u+s)))));
 let c=E.map(r=>r.reduce((a,b)=>a+b,0)), counts=[new Set(c).size];
 for(let k=0;k<2;k++){
  const key=c.map((z,i)=>z+"|"+E[i].flatMap((a,j)=>a?[c[j]]:[]).sort((a,b)=>a-b).join(","));
  const u=[...new Set(key)];c=key.map(x=>u.indexOf(x));counts.push(u.length);
 }
 if(counts.join()!=="5,20,24"||E.flat().reduce((a,b)=>a+b,0)!==116) throw Error("contact graph");
 const gcd=(a,b)=>b?gcd(b,a%b):a, F=new Map();
 for(let i=0;i<24;i++)for(let j=i;j<24;j++){
  const x=R[i][3]*R[j][3],y=A/2,g=gcd(x,y),s=(x/g)+"/"+(y/g);
  if(!F.has(s))F.set(s,[0,0]);F.get(s)[+(i!==j)]++;
 }
 const counts2={}; for(const a of F.values())counts2[a.join()]=(counts2[a.join()]||0)+1;
 if(F.size!==262||Object.entries({"1,0":22,"0,1":206,"0,2":28,"0,3":4,"1,1":2})
   .some(([k,v])=>counts2[k]!==v)||F.has("2/1")) throw Error("aspect spectrum");
 return {cells:156,adjacencyEdges:58,classes:counts,ratioMultiplicity:counts2};
}
```
