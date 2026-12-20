# The full fence chart has a six-pair tree law on a tetrahedron

In the [24-fence permutation chart](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), the moving primes are 41, 53, 61, 71. A two-residue edit swaps their assigned marks. Put the six edit labels on the six edges of a tetrahedron whose vertices are those primes. This gives the entire joint law, not just a single-prime marginal.

## Exact polynomial

Give pair ij weight w_ij, and let W be the sum of the six weights. Write L for the weighted Laplacian of the four-vertex tetrahedron, and d=4 times any principal 3-by-3 cofactor. Set e=det(2W I-L)/(2W), taking this as a polynomial after cancellation. Let A=w12+w34, B=w13+w24, C=w14+w23 be the weights of the three opposite-edge pairs. Then the weighted spanning-tree sum of the 24-chart is

    T(w) = (2W/24) d^3 e^3 [3(AB+BC+CA)]^2.

The joint probability generating polynomial for the six pair counts is T(w)/T(1), with T(1)=22799473113563136. The chart occurs independently as one Kruskal factor of a full minimum repair tree; the formula does not include other charts and does not predict actual prime blocks.

**Proof.** The graph is the Cayley graph of S4 on all transpositions; its weighted Laplacian is Σ w_ij(I−R_(ij)), with R acting in the regular representation. Use the same representation decomposition as in [the random-transposition spectral method of Diaconis and Shahshahani](https://www.imo.universite-paris-saclay.fr/~pierre-loic.meliot/symmetric/texts/Diaconis%2C%20Shahshahani%20-%20Generating%20a%20random%20permutation%20with%20random%20transpositions.pdf). The five irreducibles here are explicitly the trivial and sign lines, the standard three-dimensional sum-zero representation, its sign twist, and the two-dimensional sum-zero representation on the three pairings of four labels. These are irreducible (the last factors through S3), the two dimension-three characters differ on a transposition, and their squares of dimensions sum to 24. Each appears with multiplicity its dimension.

The sign block is 2W. The standard block is L restricted to sum-zero, with determinant d. The sign-twisted block is 2W I−L on sum-zero, with determinant e. On the three-pairings quotient, opposite tetrahedron edges act by the same transposition, so the last block is the sum-zero Laplacian of a weighted triangle, with determinant 3(AB+BC+CA). Delete the trivial eigenvalue and divide the product of all remaining eigenvalues by 24, by the matrix-tree theorem. Polynomial continuation handles zero weights.

## Two sharp dependence distinctions

For a single pair count N, the polynomial factors as the law of independent
Bernoulli(1/6) + Bin(3,1/2) + Bin(6,1/4) + Bin(2,1/3). Thus its mean is 23/6 and variance 59/24. For two distinct pair labels the covariance is

| geometry on the tetrahedron | covariance |
|---|---:|
| share a prime | −97/192 |
| opposite (disjoint prime sets) | −7/16 |

For verification by differentiation: at all weights one the sign, standard, twisted-standard, and pairing blocks are scalars 12,4,8,6 respectively. Each marked weight adds twice the negative-eigenspace projector P of its transposition. The mixed log-determinant derivative is −4 tr(PQ)/λ² per block copy. In the standard block tr(PQ) is 1/4 for touching edges and 0 for opposite edges (use the coordinate difference vectors); the complementary projectors in the twist give 5/4 and 1. In the pairing block the trace is 1/4 and 1 (opposite edges have identical image). The sign contribution uses trace 1. Inserting multiplicities 1,3,3,2 gives the table. The same block ranks for a single label, 1,1,2,1, give the one-label law.

Summing the three incident pair counts gives a prime's total edits. Its variance is 139/32, and any two different prime totals have covariance −139/96, hence correlation −1/3. The no-shared-prime pairs compete *less* than pairs sharing a prime, but both are negatively correlated. The three-pairing block above explains why opposite edges are still coupled: it identifies them. For a support consequence, deleting two opposite pair labels leaves exactly 587068342272 spanning trees. This is not a prediction from the individual edit probabilities.

## Replay

The code checks the formula against integer cofactors on the uncontracted graph. Identity (1,1,1,1,1,1) checks the previously counted chart; unequal weights check the distinction erased by making every label equal.

```js
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const perms=a=>a.length?a.flatMap((s,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[s,...p])):[[]], V=perms([0,1,2,3]);
function det(a){let b=1n;for(let k=0;k<a.length-1;k++){let p=a[k][k];if(!p)return 0n;for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(p*a[i][j]-a[i][k]*a[k][j])/b;b=p;}return a.at(-1).at(-1);}
function lap(n,E){const L=Array.from({length:n},()=>Array(n).fill(0n));for(let [i,j,z] of E){L[i][i]+=z;L[j][j]+=z;L[i][j]-=z;L[j][i]-=z;}return L;}
function minor(L){return L.slice(1).map(q=>q.slice(1));}
function brute(w){const es=[];V.forEach((p,i)=>pairs.forEach(([a,b],k)=>{const q=p.slice();[q[a],q[b]]=[q[b],q[a]];const j=V.findIndex(t=>t.join("")===q.join(""));if(i<j)es.push([i,j,w[k]]);}));return det(minor(lap(24,es)));}
function factor(w){const W=w.reduce((s,x)=>s+x,0n),L=lap(4,pairs.map(([i,j],k)=>[i,j,w[k]]));const A=w[0]+w[5],B=w[1]+w[4],C=w[2]+w[3];const d=4n*det(minor(L)), e=det(L.map((q,i)=>q.map((x,j)=>(i===j?2n*W:0n)-x)))/(2n*W), f=3n*(A*B+A*C+B*C);return 2n*W*d**3n*e**3n*f**2n/24n;}
for(let w of [[1,1,1,1,1,1],[1,2,3,4,5,6],[10,1,1,1,1,3],[10,3,1,1,1,1],[0,1,1,1,1,0],[4,4,4,7,7,1]]){const v=w.map(BigInt),a=brute(v),b=factor(v);if(a!==b)throw Error(w);console.log(w,String(a));}
```
