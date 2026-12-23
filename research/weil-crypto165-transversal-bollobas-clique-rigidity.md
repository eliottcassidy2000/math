# Transversal set-pair capacity: exact two-coordinate rigidity and a three-coordinate break

2026-12-23 · cyclic session 46/223, directory 000165.

Source: [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000165-ram-nondeterministic-linear-time/README.md). Read in full. Its coordinate swaps motivate an abstract set-pair geometry below. No audit of the word-RAM time separation, Lean, or general communication protocols.

## Definitions and capacity

Let A_i be alphabets of sizes q_i≥2, i=1,…,k. A marked oriented pair (x,y) of words is admissible if x_i≠y_i for every i. A family F is mutually intersecting if for each distinct (x,y),(u,v) in F, x and v agree in some coordinate and u and y agree in some coordinate. This is a transversal version of the classical Bollobás set-pair condition. Think of a coordinate as a named local directed edge, and cross-agreement as one shared endpoint.

**Theorem 1.** |F|≤2^k, and this is sharp. Indeed even the ordered one-sided condition x^a_i=y^b_i for some i whenever a<b suffices.

Proof: embed each alphabet injectively in Q, via z↦c_i(z). Define H_ab=∏_i(c_i(x^a_i)−c_i(y^b_i)). Its diagonal is nonzero. The cross condition makes it diagonal (or triangular for the ordered condition). Yet expanding the product gives 2^k rank-one matrices, so |F|=rank H≤2^k. Equivalently, the local two-dimensional wedge pairings tensor. Choose a pair of symbols in each coordinate and all 2^k orientations to attain equality. This partitions the whole admissible universe into ∏_i C(q_i,2) equal families, so that number is exactly the minimum number of mutually intersecting families covering the universe. This is a purely combinatorial cover result, not an arbitrary-code bound.

## Exact classification at two coordinates

**Theorem 2.** Every four-member mutually intersecting family at k=2 has a single common unordered symbol pair in at least one coordinate. Within each of its two orientations in that coordinate, the other coordinate is a reversed pair, independently selectable. With C_i=C(q_i,2), the total number of labeled maximum families is C_1 C_2(C_1+C_2−1); exactly C_1 C_2 are ordinary Cartesian orientation squares. The rest have two different local pairs on their two sides.

Proof. First exclude a pair A,B that share no exactly reversed coordinate. Relabel A=(0,0)→(1,1). The two cross agreements between A and B must be in different coordinates (otherwise an exactly reversed coordinate exists). After swapping axes, B=(1,2)→(2,0), with labels independent per coordinate. In particular the unused labels must differ from 0 and 1, since an exactly reversed coordinate was excluded. A third member C has source either (1,0) or (2,1): both cross agreements with A and B must hold. Its target must be (0,2) or (1,0). Imposing different source and target symbols in each coordinate leaves:
(1,0)→(0,2), (2,1)→(0,2), (2,1)→(1,0).
The first two share target, the last two share source, and in the first/last combination the last source does not agree anywhere with the first target. No two can coexist. Thus any four-member family has every pair exactly reversed in at least one coordinate.

For each coordinate, draw edges between family members whose coordinate pairs are exactly reversed. These form disjoint complete bipartite graphs, indexed by unordered symbol pairs. If no single unordered pair contains all four members, that graph has at most two edges (partition into groups of sizes at most three). If both coordinates had this property, at most four of the six family edges could be covered. Hence some coordinate has one common unordered pair. Each orientation contains at most two members by the k=1 bound applied to the other coordinate. There are exactly two in each, using reverse orientations of one pair there. Conversely any choices satisfy mutual cross-agreement. Counting yields C_1 C_2²+C_2 C_1²−C_1 C_2. QED.

## First nonrecursive maximum, at three coordinates

For q_i≥3, start on the orientation cube {0,1}³. Select three disjoint edges
(*,0,0), (0,*,1), (1,1,*)
and two isolated points (0,1,0),(1,0,1). Replace the local unordered pair {0,1} by {0,2} on each selected edge in its free coordinate. The opposite orientation is always its target. Explicit family:
000 → 211
001 → 120
010 → 101
021 → 100
200 → 011
101 → 010
110 → 002
112 → 000

Two points in the same named edge agree crosswise on the free coordinate. Two distinct subcubes (including singleton points) have opposite fixed bits on some coordinate, which is never relabeled there; thus both directed cross-agreements survive. Each coordinate uses two different unordered pairs, so no coordinate can serve as a common first binary split. The 8-member maximum is not in the whole two-coordinate recursive grammar. For k>3 tensor this family with other ordinary cubes to preserve the nonrecursive three-axis minor. (This latter product may have a common pair in an added coordinate.) With all alphabets size two, there is only the ordinary full cube. Thus k=3, q=3 is the first break in uniform alphabet size and coordinate count.

There is a useful product-basis interpretation: at capacity, rank-one pure tensors indexed by x form a basis and the y tensors give a dual basis after diagonal normalization through the wedge form. A basis may be globally invertible while lacking a common first coordinate. Compare the independently studied [orthogonal product basis classifications](https://arxiv.org/abs/1606.06254); our pairing is bilinear and directed, not necessarily Hermitian orthogonality.

## Historical bridges

- [Signed cube packets and integer clock gate](https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/05-knowledge/results/cube_unitary_clock_packets_20261018n.md): previously the cube is a support graph of a signed coefficient matrix; here three named edge switches retain exact tensor dimension despite destroying a single global coordinate chart.
- [Two closest carousel domino alignments](https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/05-knowledge/results/heraclitus_carousel_twins_optimal_domino_alignments_second_edit_gap_20261212.md): retaining each paired label instead of merely the spectrum is what distinguished alignments. Our two-axis theorem gives all pair alignments; three axes admit three disjoint twisting dominoes.
- [Affine ADE signed domino table](https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/research/koizumi-complete-affine-ade-signed-domino-table.md): separated spectral growth and exceptional zeros. Here full dimension 2^k is an exact rank budget while the local zero incidence is stricter and controls the grammar; the three-axis change occurs without a rank loss.
- [Peer minimal critical null support](https://github.com/eliottcassidy2000/math/commit/546a6011d41d9915986ddf67255221271eb8b207): 2^k there forces a single alternating cube in the subset-marginal model. Our capacity also equals 2^k but at k=3 the transversal intersection constraint allows twisting. Distinguish these two equality classifications.

## Independent enumeration (uniform q=2,…,6)

q | all four-member families | ordinary | common first pair
--|--:|--:|--:
2 | 1 | 1 | 1
3 | 45 | 9 | 45
4 | 396 | 36 | 396
5 | 1900 | 100 | 1900
6 | 6525 | 225 | 6525

Total 8,867 four-member families; every one passed the classification. Also all 64 ordered comparisons in the explicit triple family independently checked. Reproduce with JS:

```js
for (let q=2;q<=6;q++){
  const v=[];
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)
    for(let c=0;c<q;c++)for(let d=0;d<q;d++)
      if(a!==c&&b!==d)v.push([a,b,c,d]);
  const A=v.map((x,i)=>v.map((y,j)=>j>i&&
    (x[0]===y[2]||x[1]===y[3])&&
    (y[0]===x[2]||y[1]===x[3])?j:-1).filter(j=>j>=0));
  let n=0,plain=0;
  function go(s,cs){
    if(s.length===4){
      const p=[0,1].map(k=>new Set(s.map(i=>
        [v[i][k],v[i][k+2]].sort().join(','))).size);
      if(!p.includes(1))throw Error('nonrecursive square');
      n++;plain+=p.every(t=>t===1);return;
    }
    for(let z=0;z<cs.length;z++)
      go([...s,cs[z]],cs.slice(z+1).filter(j=>A[cs[z]].includes(j)));
  }
  go([],v.map((_,i)=>i));
  let C=q*(q-1)/2;
  if(n!==C*C*(2*C-1)||plain!==C*C)throw Error('count');
}
```

Open within the model: classify all maximal three-coordinate families, in particular whether the genuinely three-axis cases admit a finite list of subcube templates. No unrestricted circuit lower bound, P vs NP, or open number-theory conjecture follows.
