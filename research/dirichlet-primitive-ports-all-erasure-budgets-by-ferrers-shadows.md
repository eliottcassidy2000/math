# Every erasure budget on the primitive-conductor port board

The [primitive-conductor port construction](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md) reduces a residue-coset grid to vectors whose every coordinate line sums to zero. Its one-erasure result is the first nontrivial case of a complete Ferrers minimization formula. This prices preservation of **some** nonzero pure-conductor vector, not isolation of an arbitrary individual character and not GRH positivity.

In a single grid of shape (k₁,…,kᵣ), define B=∏ᵢ{0,…,kᵢ−2}, assuming every kᵢ≥2. If any kᵢ=1 the sector is zero. Let d_t be the least bank supporting a t-dimensional pure subspace. Then

    d_t = min over downsets L⊆B, |L|=t, of  Σ_(x∈L) 2^#{i:x_i=0}.

The exact bank surviving any e erasures has size d_(e+1). If there are c CRT cosets, min-plus convolve their single-grid tables c times. In particular for modulus 45 the sizes from zero through eleven erasures are **4, 6, 8, 9, 11, 12, 16, 18, 20, 21, 23, 24**. At modulus 105 they begin **8, 12, 16, 18, 22, 24, 28, 30** and have full dimension 15 in 48 ports.

## 1. Convert the line sums to evaluations with marked weights

Choose kᵢ distinct rational nodes in direction i, and multiply the univariate evaluations by
     
    ω_i(a)=1 / ∏_(b≠a)(a−b).

For every polynomial of degree ≤kᵢ−2, the sum of weighted values is zero, by taking the top coefficient in its Lagrange interpolation formula. Dimensions agree, so this is exactly the line-sum kernel on that axis. Tensoring the isomorphisms identifies the whole pure space with multivariate polynomials of individual degrees at most kᵢ−2, evaluated with nonzero product weights. Nonzero weights preserve support. This is the individual-degree version of the [Cartesian-code footprint method of Beelen–Datta](https://arxiv.org/abs/1706.02114). The proof below works over Q or C and keeps the arithmetic port address during that conversion.

## 2. Footprint gives the exact shadow, and compression gives Ferrers weights

Choose t independent polynomials with distinct leading monomials, by elimination in any fixed monomial order. For every larger grid exponent b dominating one such leading exponent a, multiply the corresponding polynomial by X^(b−a). Reduce by the univariate grid-vanishing polynomials. The leading monomial X^b survives and smaller terms stay smaller, since the reductions are monic. These shadow-indexed evaluations are independent, and vanish on the common zero set of the t polynomials. Their dimension is therefore a lower bound for the union support.

Every shadow bound is attained: for each a take the product of the univariate factors vanishing on the first aᵢ nodes in direction i. Its leading exponent is a and its support is exactly the upper orthant based at a. The polynomials are independent for distinct a (or by their triangular basis of Newton evaluations). Thus d_t is exactly the smallest union of t such shadows.

Reflect coordinate i by writing x_i=kᵢ−2−aᵢ; the shadow becomes a union of boxes 0≤y_i≤x_i+1. In each fiber of selected x parallel to one axis, compress toward zero. For fixed y in all the other coordinates, the one-dimensional slice of the union is an initial interval whose endpoint is the maximum x_i+1 over eligible fibers. Compression cannot increase any of these maxima. Repeated compression terminates at a downset because each nontrivial move decreases the sum of all selected coordinates. For a downset the union consists exactly of y for which (max(y_i−1,0))_i lies in the downset, so its cardinality is Σ_x 2^#{i:x_i=0} as claimed. This is a literal weighted Ferrers diagram, not a size analogy.

A bank of dimension t survives any t−1 erasures since each erasure imposes at most one scalar equation. Conversely, choose t independent coordinate readings on the supported t-dimensional subspace and erase them; their vanishing kills it. For a direct sum of coset grids the supported dimension is the sum of the per-grid dimensions, hence the min-plus convolution.

## 3. A closed formula in two prime directions

For one k×l grid and t≥1, the exact budget is

    d_t = t + 1 + min{ a+b : 1≤a≤k−1, 1≤b≤l−1, ab≥t }.

A connected bipartite graph with a+1 and b+1 active vertices on its sides can realize any cycle rank t up to ab: start with a tree and add t edges. Conversely, any support of total cycle rank at least t can be made connected by identifying one same-side vertex across each pair of nontrivial components, which preserves the edge count and cycle rank and never exceeds either original side capacity. Discard isolated vertices. The connected graph then uses at least t+a+b+1 edges and necessarily ab≥t. This gives the same answer directly as the tensor-Ferrers method. In particular the optimum need not preserve a whole rectangular board.

Three archive parallels: [guarded Zeckendorf split registers](https://github.com/eliottcassidy2000/math/blob/b9e522a8ae867e5c0abe373d9b6792120d66136a/05-knowledge/results/guarded_ternary_collatz_reciprocity_998001_20261209/ESCAPE.md) encode what is allowed to move on each axis; [Gilbreath physical-deficit cycle sums](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md) keep the actual named graph rather than just incidence counts; and [two-grid geodesic charges](https://github.com/eliottcassidy2000/abstract-structures/blob/eb28defbcb43ce7a6b6a7ebe8771396d3154d227/abstract-concepts/golden-geodesic-two-grid-curvature-fractal-seam.md) supply another exact split into simultaneous coordinate reads and cycle directions.

## Exact replay

Direct rank tests on 336,472 candidate banks verify the downset formula across eight small grids, then compute the q=45 and q=105 tables. The field switch in this finite verification is valid because the rank matrices are chosen with entries 0,±1 and the Hadamard bounds recorded in the checker are less than 1009.

```js
function words(S){return S.reduce((a,n)=>a.flatMap(x=>Array.from({length:n},(_,i)=>[...x,i])),[[]]);}
function downset(S){
 const X=words(S.map(n=>n-1)),K=new Map(X.map((x,i)=>[x.join(','),i])),L=X.map(x=>x.reduce((a,v,i)=>{if(v){let y=x.slice();y[i]--;a|=1<<K.get(y.join(','));}return a;},0));
 const W=X.map(x=>2**x.filter(v=>!v).length),D=Array(X.length+1).fill(Infinity);
 for(let s=0;s<1<<X.length;s++){let d=0,w=0,okay=true;for(let i=0;i<X.length;i++)if(s>>i&1){if((s&L[i])!==L[i]){okay=false;break}d++;w+=W[i];}if(okay)D[d]=Math.min(D[d],w);}
 return D;
}
function exact(S){
 const X=words(S),B=words(S.map(n=>n-1)),P=1009;
 const R=X.map(x=>B.map(b=>b.reduce((a,v,i)=>a*(x[i]===S[i]-1?-1:+(x[i]===v)),1)));
 function rank(A){let r=0;for(let c=0;c<B.length&&r<A.length;c++){let j=A.findIndex((x,i)=>i>=r&&x[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let a=A[r][c];for(let i=r+1;i<A.length;i++){let b=A[i][c];if(b)for(let k=c;k<B.length;k++)A[i][k]=((a*A[i][k]-b*A[r][k])%P+P)%P;}r++;}return r}
 const d=Array(B.length+1).fill(Infinity);
 if(B.length**(B.length/2)>=P)throw Error("Hadamard");
 for(let mask=0;mask<1<<X.length;mask++){
  const T=[];let size=0;for(let i=0;i<R.length;i++)if(mask>>i&1)size++;else T.push(R[i].slice());
  const k=B.length-rank(T);for(let j=0;j<=k;j++)d[j]=Math.min(d[j],size);
 }
 return d;
}
function convolve(A,B){const Z=Array(A.length+B.length-1).fill(Infinity);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)Z[i+j]=Math.min(Z[i+j],A[i]+B[j]);return Z;}
function replay(){
 let cases=0;
 for(const S of [[3],[4],[2,3],[3,3],[3,4],[2,2,3],[2,3,3],[2,2,2,2]]){
  if(String(downset(S))!==String(exact(S)))throw S;
  cases+=2**S.reduce((x,y)=>x*y,1);
 }
 const d=downset([3,4]);
 return {cases,q45:convolve(d,d),q105:downset([2,4,6])};
}
console.log(replay());
```
