# The 64 Petersen signed covers: determinant spectrum and tournament blindness

Rotation 63/223 (037). Source inspiration: an abstract distance invariant can fail to retain another structural invariant; no cryptographic analysis or algorithm. We work exclusively with signed graphs and triangulated surfaces.

## The 64 classes
Let vertices be the ten duads of {0,1,2,3,4}, adjacent iff disjoint (Petersen). A sign on each of 15 edges modulo vertex switching has 2^(15−10+1)=64 classes. For sign ε_e=±1 put Lε=3I−Aε, where Aε is signed adjacency, and w=min number of negative edges over switches. Exact census:

| w | det Lε | classes |
|---:|---:|---:|
|0|0|1|
|1|3200|15|
|2|4608|30|
|2|5120|15|
|3|5184|2|
|3|6144|1|

This distinguishes the two weight-three kinds. The all-negative class gives 6144=6·4^5·1^4 from Petersen adjacency eigenvalues 3,1,−2 with multiplicities 1,5,4. It is the unique largest determinant. The projective-plane orientation double cover is different: an explicit six-vertex hemi-icosahedron has triangular faces 015,125,235,345,045,013,023,024,124,134. Orient each by increasing vertex names. The face boundary Gram BᵀB has diagonal 3 and off-diagonal ±1, hence a signed Lε. Direct determinant 5184, so it cannot be the all-negative class, even after any graph isomorphism.

In the connected signed double cover, Laplacian spectrum is the union of the ordinary and signed Laplacian spectra, by splitting functions into equal and opposite values on sheets. Thus τ(cover)=τ(Petersen) det(Lε)/2=1000 det(Lε) for nontrivial classes (ordinary τ=2000). In particular projective orientation cover has 5,184,000 spanning trees, while the bipartite double cover has 6,144,000. Both have optimal seam count three, not equal integrated geometry.

## Tournament-induced seam map has only two images, not 64
Given any binary orientation difference on the ten edges of K5, put on each Petersen seam the XOR of the four comparisons crossing its two disjoint duads. A single edge uv flip changes the seam iff u and v lie in opposite duads. Define b(D)=1 iff a duad D intersects {u,v}. On adjacent duads D,E,
    flip(DE)=1+b(D)+b(E) over F2.
Indeed, the two disjoint duads cannot both avoid {u,v}; if both meet them they contain one each and the comparison crosses, otherwise exactly one meets. Hence each single flip contributes the same nonzero all-negative switching class. The map on the ten tournament bits therefore has rank one modulo Petersen vertex switches, with exactly 512 inputs on each of the two classes.

This gives a stronger obstruction than merely the six pentagon checks: **no** tournament-derived four-cross-comparison sign, relative to the all-positive reference, gives either 5184 orientation class. Changing reference by a fixed geometric marking can shift the two-image coset but cannot enlarge it. In particular there are 64 Petersen seam classes and 64 order-five rooted tournament tiling addresses, but the natural four-comparison dictionary forgets five bits after quotienting. It will not inherit the surface orientation geometry without more marks.

## Replay
Use lexicographic duads V, lexicographic disjoint pair edges E. Generate 512 distinct cut masks by subsets of the first nine vertices. For each 15-bit sign word take min(word XOR cut) as canonical representative. For each of 64 representatives enumerate those 512 words to compute minimum weight, and compute determinant of integer 10×10 Laplacian using fraction-free elimination or exact Gaussian elimination. For every one of 1024 ten-bit edge masks use four cross comparisons per seam and reduce modulo cuts; histogram has only canonical masks 0 and 73 (512 each) in the stated ordering. Canonical mask of all fifteen negative edges is 73. For hemi-icosahedron, build column boundary of each of the ten stated faces using alternating deletion signs, and compute determinant of Gram, 5184. This exact finite census is not a general tournament reconstruction or absolute shtuka theorem.

## Source archive bridges
- [64 pentagon switch states and Smith defects](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-64-pentagon-switch-states-and-smith-defects.md): a different six-bit parameter lives in choice of faces, not all seam classes.
- [Hemi-icosahedron orientation witness after edge erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hemiicosahedron-orientation-witness-after-edge-erasure.md): three-transition orientability price, compared here with distinct global tree determinants.
- [Five-label Petersen boundary holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/five-label-petersen-boundary-holonomy/README.md): its pentagon parity relation is extended here to the exact rank-one quotient and determinant separation.
- Peer Heraclitus' [orientation erasure proof](https://github.com/eliottcassidy2000/math/blob/500f0581ac12d7f9d5858022209da4923139b638/research/heraclitus_hemiicosahedron_orientation_erasure_pentagon_six_cycle_20261215.md): same seam price does not determine the global tree count.

Natural next problem: attach five independent physical tournament marks to realize the missing seam directions, preserving relabeling equivariance; the rank-one obstruction makes any purely four-cross parity extension impossible.
