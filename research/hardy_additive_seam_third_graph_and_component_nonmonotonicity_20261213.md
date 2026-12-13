# First, second and third seam levels have 8, 1 and 4 components

Use [Hadamard's third-cost classification](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) for q=2^r≥65,536. Regard a bad mask as an undirected graph, forgetting the row marks. Write t=q/8. At the minimum the graph is eight disjoint K_t. At the second cost it is [a connected eight-clique graph with a partially joined center](https://github.com/eliottcassidy2000/math/commit/20c1c01944e0163841bff4a131d53710867a91c0). At the third cost it instead has **four components**. Hence moving up the first three distinct costs does not monotonically coarsen the connected-component partition, even up to its number of blocks.

At the third cost the edit covector is nonzero and annihilates the common fiber direction. It therefore adds a star from one vertex v to precisely four whole *other* optimal cliques. Its degree is 5t−1, while every other row has degree at most t. The components after deleting v are one K_(t−1) and seven K_t. In the full graph the center restores the smaller clique and links it to four of the full cliques; the other three remain isolated components. This also gives exactly one unlabeled graph at the third level. There is one orbit under affine changes of marked coordinates as well, by transitivity of the quotient linear group on nonzero covectors and translations on the edited row.

The graph automorphism group is
```
S_(t−1) × (S_t wr S_4) × (S_t wr S_3).
```
Indeed all graph symmetries fix v and its original clique, may interchange its four attached cliques, and independently interchange the three detached cliques. Inside each class they may permute vertices arbitrarily. The order is (t−1)!(t!)^7·4!·3!.

The characteristic polynomial of the adjacency matrix is
```
(λ+1)^(q−9) (λ−(t−1))^6 det(λ I_3 − Q),
Q = [[0,t−1,4t], [1,t−2,0], [1,0,t−1]].
```
The graph partitions into nine cells (the center, the rest of its clique, and the seven other cliques). Vectors summing to zero within a single cell account for q−9 eigenvalues −1. Vectors supported on a detached clique and constant there give three independent eigenvalues t−1; contrasts among the four attached clique constants give three more. The remaining three dimensions are constant on the center, its own other vertices, and its four attached cliques together, giving Q.

On the binary matrix side the sole bridge between the connected and disconnected near-optimal shapes is the restriction of the edit covector to the common fiber direction: nonzero yields a split in every fiber and a connected mask, while zero yields full-or-empty attachments. This is about the simple graph of bad pairs, not the strong-component topology of the original marked tournaments. The graph can recover its repaired component partition and edited center, but not numerical affine coordinates.

## Shape replay (single-row constructions, not optimization at small sizes)

```js
for(const q of [64,128,256]){
 const t=q/8, phase=x=>Math.floor(x/t);
 const edge=(x,y)=>x!==y && ((phase(x)===phase(y))!==((x===0||y===0)&&Boolean((phase(x)^phase(y))&1)));
 const cls=x=>x===0?0:phase(x)===0?1:edge(0,x)?2:3;
 const P=[[0,t-1,4*t,0],[1,t-2,0,0],[1,0,t-1,0],[0,0,0,t-1]];
 let M=0;
 for(let x=0;x<q;x++){
  const d=[0,0,0,0];
  for(let y=0;y<q;y++)if(edge(x,y)){d[cls(y)]++;M+=+(x<y);}
  if(d.join()!==P[cls(x)].join())throw Error(q+" / "+x);
 }
 const seen=new Set(),sizes=[];
 for(let x=0;x<q;x++)if(!seen.has(x)){
  const work=[x];seen.add(x);
  for(const y of work)for(let z=0;z<q;z++)if(!seen.has(z)&&edge(y,z)){seen.add(z);work.push(z);}
  sizes.push(work.length);
 }
 if(M!==8*t*(t-1)/2+q/2||sizes.join()!==[5*t,t,t,t].join())throw Error(q);
 console.log({q,M,sizes});
}
```
