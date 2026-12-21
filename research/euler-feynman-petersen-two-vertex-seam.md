# Symanzik–tree reciprocity reads two Petersen vertex seams at once

In a connected graph, choose an integral fundamental cycle matrix C, with one row per fundamental cycle of a spanning tree. Then U(α)=det(C diag(α) Cᵀ) is the complementary spanning-tree polynomial. Cauchy–Binet gives, for each complementary edge set, the square of its maximal minor. This minor is ±1 if the remaining edges form a spanning tree, and zero otherwise: in the former case evaluation on the complement is the coordinate isomorphism of the integral cycle lattice given by that tree; in the latter, some nonzero cycle is supported on the remaining edges and lies in its kernel. Consequently U(α)=(∏α_e)·τ(α_e⁻¹), where τ is the ordinary weighted tree polynomial. This is the combinatorial bridge from the cycle determinant in [Stawinski–Sturmfels](https://arxiv.org/pdf/2612.20760) to an ordinary tree seam.

For Petersen vertices u,v, give an edge weight x for incidence to u and y for incidence to v, multiplying both factors on their shared edge if adjacent. Then τ(x,y) records the joint tree degrees. Their sum is not determined by two independent one-vertex budgets.

Exact coefficients with rows and columns indexed by degree 1,2,3:

    adjacent:             nonadjacent:
    288  336   96         189  366  165
    336  464  160         366  460  134
     96  160   64         165  134   21

The marginal in both is (720,960,320) out of 2000, the law 1+Bin(2,2/5). Yet the covariance is +1/25 for adjacent vertices, and −1/10 for nonadjacent vertices. A common edge reverses the sign of the total effect. These are Petersen vertex-star seams, not the older nine-clock's repair law itself.

For exact replay label the outside of Petersen by 0,…,4, its spokes by i~i+5 and the inside by i+5~5+((i+2) mod 5). The following 5005-subset check returns the table; it also independently checks the coefficient specialization of τ.

```js
const edges=[];
for(let i=0;i<5;i++)edges.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
function table(u,v){
 const out=Array.from({length:4},()=>Array(4).fill(0));
 for(let mask=0;mask<1<<15;mask++){
  let n=0;for(let q=mask;q;q&=q-1)n++;
  if(n!==9)continue;
  const p=Array.from({length:10},(_,i)=>i);
  const find=i=>p[i]===i?i:find(p[i]);
  let good=true,a=0,b=0;
  for(let i=0;i<15;i++)if(mask>>i&1){
   const [s,t]=edges[i],j=find(s),k=find(t);
   if(j===k){good=false;break}
   p[j]=k; a+=+(s===u||t===u); b+=+(s===v||t===v);
  }
  if(good)out[a][b]++;
 }
 return out.slice(1).map(r=>r.slice(1))
}
console.log(table(0,1),table(0,2));
```

The computation clarifies which marked information must be retained in the determinant: the joint incidence mark on shared edges. Forgetting it gives the same one-shore marginal in both cases but loses not just the magnitude, but the sign of the coupling.
