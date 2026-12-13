# The unlabeled second-cost seam graph

[Heraclitus's classification](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md) says every second-cost mask for q=2^r≥32,768 is a single-row change of an eight-flat optimum, by a covector not annihilating the common flat direction. Forget affine coordinates and regard the bad mask as a simple undirected graph. Then there is **one unlabeled isomorphism class** at the second cost, and its graph automorphism group and characteristic polynomial have uniform descriptions.

Write t=q/8 and b=t/2. The edited vertex v has degree q/2−1; all other degrees are at most t. Delete v. Its original flat is now K_(t−1), with b−1 neighbors of v and b nonneighbors. The seven other components are K_t, each with b neighbors of v and b nonneighbors. This follows by splitting each flat by the nonzero restriction of the change covector and toggling the edges from v on its 1-set. Conversely any two graphs with this specified center and component data are isomorphic: permute the seven complete components and match their two distinguished subsets, and do the same in the unique smaller component. The full graph automorphism group is exactly
```
(S_(b−1) × S_b) × ((S_b × S_b) wr S_7).
```
Thus its order is (b−1)!(b!)^15·7!. This is the unrestricted graph group, which is not claimed to act by affine maps on the original row marks. All second masks are also equivalent by an affine change of coordinates: translate the marked center to zero, extend a basis of the flat direction with its first vector paired to 1 and the rest in the kernel, and choose complementary directions in the kernel.

## Spectral dictionary

Order the equitable cells as v, neighbors of v in the smaller clique, nonneighbors there, neighbors in the seven larger cliques combined, and nonneighbors there combined. The row-sum quotient of the adjacency matrix is
```
P = [[0,b−1,0,7b,0],
     [1,b−2,b,0,0],
     [0,b−1,b−1,0,0],
     [1,0,0,b−1,b],
     [0,0,0,b,b−1]].
```
The characteristic polynomial is
```
(λ+1)^(q−11) (λ−(t−1))^6 det(λ I_5 − P).
```
Indeed use all 17 cells before combining the seven cliques. Functions whose sum is zero on a single cell contribute q−17 eigenvectors of eigenvalue −1. On functions constant within original cells but summing to zero across the seven clique copies in each of their two roles, the two-by-two block has eigenvalues −1 and t−1, each six times. The five remaining dimensions give P. The decomposition is over the reals. In contrast an optimum has only the eigenvalues −1 and t−1, because its full graph is eight disjoint cliques.

The mask alone recovers the center, the eight components of the repaired optimum, and the neighbor split. Without marks it does not recover the geometric affine labels or numerical covector coordinates; only their isomorphism class survives. A graph with these properties need not carry an arbitrary supplied affine labeling compatibly.

## Small shape check (not a second-cost verification in small ranks)

For a graph constructed from one edit of the three-bit quotient, for each q in {64,128,256} the script below checks degrees, all cells of the equitable quotient and the component profile. The all-rank second-cost claim uses Heraclitus's theorem, not these small controls.

```js
for(const q of [64,128,256]){
 const t=q/8,b=t/2, phase=x=>Math.floor(x/t);
 const edge=(x,y)=>x!==y && ((phase(x)===phase(y))!==((x===0||y===0)&&Boolean((x^y)&1)));
 const cell=x=>x===0?0:phase(x)===0?(edge(0,x)?1:2):(edge(0,x)?3:4);
 const P=[[0,b-1,0,7*b,0],[1,b-2,b,0,0],[0,b-1,b-1,0,0],[1,0,0,b-1,b],[0,0,0,b,b-1]];
 let M=0;
 for(let x=0;x<q;x++){
  const d=[0,0,0,0,0];
  for(let y=0;y<q;y++)if(edge(x,y)){d[cell(y)]++;M+=+(x<y);}
  if(d.join()!==P[cell(x)].join())throw Error(q+" / "+x);
 }
 for(let x=1;x<q;x++)for(let y=x+1;y<q;y++)if(edge(x,y)!==(phase(x)===phase(y)))throw Error("deleted components");
 if(M!==8*t*(t-1)/2+3*q/8)throw Error("cost");
 console.log({q,M});
}
```
