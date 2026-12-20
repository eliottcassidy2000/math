# Laminar register cuts factor the full permutation fence's tree law

In the [full 24-fence chart](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), fix any two of its four prime labels. Let X count tree edges editing exactly one of the two, Y count edges editing both, and Z count edges editing neither. For the uniform spanning tree of the chart, X+Y+Z=23 and the **joint** probability generating function for (X,Y) is
```
x^5 · ((1+x)/2)^3 · ((x+y)/2)^3 · ((1+x+y)/3)^2
    · ((1+3x)/4)^3 · ((3x+y)/4)^3 · ((1+2x+y)/4)^3
    · ((1+4x+y)/6).
```
The law of all three is obtained by homogenizing to degree 23. In particular the two selected primes are never edited together with probability 135/16384, and Cov(Y,Z)=−7/16. The number touching at least one selected prime is
```
11 + Bin(3,1/2) + Bin(2,2/3) + Bin(6,3/4) + Bernoulli(5/6),
```
with independent terms (set y=x). This supplements [Cauchy's single-prime law](https://github.com/eliottcassidy2000/math/blob/4c961f153dec2cdf33994bfa86974b31d34d5fba/research/cauchy-gilbreath-optimal-fence-single-prime-edit-distributions.md). By that law the single-prime variance is 139/32; exchangeability and the deterministic total of 46 edit incidences give Cov(N_i,N_j)=−139/96 for distinct prime labels in this chart. Independence of the displayed categorical draws is not independence of named edges or of per-prime edit totals.

## General mechanism: laminar register families

The full chart is the Cayley graph on permutations of m labels with all swaps. For a cluster C of labels, let L_C be the sum of the operators I−R_(ij) over swaps within C, with R acting on permutations by swapping named positions. If clusters are disjoint, their swaps commute. If C⊆D, the sum of swaps in D is invariant under conjugation by permutations of D, hence L_D commutes with every swap in C and with L_C. Consequently all cluster sums of a laminar family commute.

Take a rooted hierarchy partitioning every cluster into child clusters down to singletons. Color a swap by the smallest cluster containing both labels. Its color Laplacian at C is L_C minus the sum of the L_D at its children. This is positive semidefinite because it is the Laplacian of the swaps of that color. The color Laplacians commute and are real symmetric, so they diagonalize together. In each nonconstant eigenmode at least one color eigenvalue is positive since the total graph is connected. The weighted matrix-tree theorem, dividing by the unweighted count, gives a product of linear factors whose coefficients are the color eigenvalues normalized by their sum. Thus the full distribution is a sum of independent categorical draws. It applies to any laminar hierarchy on the full chart, not automatically to restrictions or overlapping sets that do not form such a hierarchy. [Riemann's one-forbidden-cell argument](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md) is a separate compression result.

For the two selected labels in S4, the categories are the selected pair, the complementary pair, and the four cross pairs. In the general m-label split into k and m−k, the minimum number of cross-pair edges is binom(m,k)−1: before cross edges, the Cayley graph has exactly that binomial number of components, and one can connect their quotient with a tree and choose independent interior trees. This is a support statement, not an assertion that the distribution has that many independent random edges.

## Exact 24-chart certificate

Both the weighted spanning-tree polynomial and the product have degree at most 23 in each variable. They agree after normalization at the 24×24 grid of distinct positive integer pairs in this replay, proving equality by interpolation in each variable. The pivot positivity comes from positive conductances and the connected reduced Laplacian. The probability of Y=0 and the covariance follow by reading the factors: only factors with both y and a constant contribute −Pr(Y)Pr(Z) per draw.

```js
function permutations(S){if(!S.length)return [[]];return S.flatMap((a,i)=>permutations(S.filter((_,j)=>i!==j)).map(t=>[a,...t]));}
function det(A){let d=1n;for(let k=0;k<A.length-1;k++){let p=A[k][k];if(p===0n)throw Error("pivot");for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/d;d=p;}return A.at(-1).at(-1);}
const V=permutations([0,1,2,3]),I=new Map(V.map((v,i)=>[v.join(),i]));
function joint(x,y){let L=V.map(()=>V.map(()=>0n));for(let a=0;a<V.length;a++)for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=V[a].slice();[v[i],v[j]]=[v[j],v[i]];let b=I.get(v.join()),w=j<2?y:i<2?x:1n;L[a][a]+=w;L[a][b]-=w;}return det(L.slice(0,-1).map(r=>r.slice(0,-1)));}
const N=22799473113563136n;

for(let x=1n;x<=24n;x++)for(let y=1n;y<=24n;y++){
 const b=2n**6n*3n**2n*4n**9n*6n;
 const a=x**5n*(1n+x)**3n*(x+y)**3n*(1n+x+y)**2n*(1n+3n*x)**3n*(3n*x+y)**3n*(1n+2n*x+y)**3n*(1n+4n*x+y);
 if(joint(x,y)*b!==N*a)throw Error(String([x,y]));
}

```

The [marked minimum-tree factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) identifies the uniform local chart inside the global optimal tree. The [atlas's named gluing principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explains why the two classes cannot be collapsed to their cost, while the [tournament phase-versus-orbit calculation](https://github.com/eliottcassidy2000/math/blob/4a220a20aba7ea85205fab6d46c68b9d02a7958c/research/weil-rule172-maximal-phase-versus-orbit-basins.md) is another instance where the observed marginal and the joint state have different weights. This is exact mathematics of fence repairs, not a claim that the protected sites occur as consecutive primes.
