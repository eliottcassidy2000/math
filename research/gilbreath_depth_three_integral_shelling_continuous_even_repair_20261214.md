# Integral shelling of the 64 physical Gilbreath chambers

**Scope.** Let R=Z[x,y,z], let P be the ordinary algebra of geometrically continuous integral polynomial charts on the depth-three fan, and let C consist of the charts in P that are one *global polynomial modulo 2*. Thus C=R+2P. It embeds in the repaired facet algebra: an ordinary continuous jump is divisible by the primitive facet equation, and a global mod-two read makes the jump divisible by twice that equation. This note computes C without divided reads. It does not generate the extra discontinuous sections, and does not say that divided reads cannot save marks.

**Result.** C is graded free over R with generators of degrees 0,1,2,3 in numbers (1,31,31,1). Besides the actual input and six fold marks, the sharp number of extra homogeneous marks under ordinary products, within C, is 25 linear, 31 quadratic and one cubic. The 25 linear marks can be localized singly on rays and chosen simultaneously with the homogeneous higher marks.

## 1. The 64 chambers are unimodular

Take the [physical 64-chamber fan](https://github.com/eliottcassidy2000/math/blob/56b1457156cce7de873a39a857b4143e68b21bec/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md). Start on the positive octant. The cyclic boundary rays in order are (1,0,0),(2,1,0),(1,1,0),(0,1,0),(0,1,1),(0,1,2),(0,0,1),(1,0,1). Each cone has central ray (1,1,1) and two consecutive boundary rays. Those two lie on a coordinate plane and have determinant ±1 in that plane. The center has third coordinate 1, giving a unimodular triple. Signed octants preserve this. Therefore each ray hat h_v, equal to 1 at its primitive ray and 0 at every other ray, is not merely rational: it is an integral linear chart on each cone.

## 2. Shelling gives an integral R-basis

The certified shelling below adds triangles with intersection with the old union precisely a union of full edges, with no isolated old vertices. Let F_i be the restriction face consisting of the vertices opposite those old edges in the new triangle (empty at first). Put H_i=product of h_v over F_i. No earlier triangle contains F_i: a shared edge omits its opposite restriction vertex, and there are no other shared faces. Thus H_i vanishes on earlier charts. If a section already vanishes on the earlier charts, on the new chart it vanishes on each shared edge and is divisible by each corresponding coordinate. The coordinates belong to an integral basis; their product divides the section in the polynomial ring over Z. Subtracting the quotient, viewed diagonally as an element of R, times H_i removes this chart too. Triangularity gives uniqueness. The shell has (1,31,31,1) restriction faces by size.

Fix the first chart as base. The kernel P₀ of evaluation on it has basis H_i for i>0. Then C=R⊕K with K=2P₀, giving the stated module. This is an exact integral version of the continuous part of [the degree-two hat calculation](https://github.com/eliottcassidy2000/math/blob/122f2e778597976d44e850dc121687fb329b00a0/research/heraclitus_depth_three_gilbreath_tournament_hats_quadratic_gap_20261214.md), not an identification with the [larger repaired facet algebra](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md).

## 3. Exact relative ordinary-mark budget

Since K²⊂2K, the space K/(2K+R₊K) over F₂ requires respectively 31,31,1 independent homogeneous inputs in degrees 1,2,3. The six genuine folds each have a single linear reduction mod 2 and can contribute only degree one. Thus at least 25,31,1 further marks are needed, even with arbitrary homogeneous sections in C. This counts marks, not just a particular set of hats.

For the matching integral upper bound subtract the reference linear form from each actual fold and divide by 2 for purposes of the evaluation matrix. Order the outputs as |x|,|y|,|z|,||x|−|y||,||y|−|z||, and the apex. Their six reduced residual rows at the rays (−1,0,0),(1,0,0),(0,−1,0),(0,1,0),(0,0,−1),(0,−1,−1) are
```
1 0 0 0 0 1
0 0 0 1 0 0
0 1 0 1 0 -1
0 0 0 0 1 1
0 0 1 0 1 1
0 1 1 1 0 0
```
The reference rays are (1,1,1),(0,0,1),(0,1,2). The determinant is −1. Thus the six folds together with the *doubled* hats on the remaining 25 nonreference rays span all linear elements of K over Z. For the higher degrees add 2H_i for each shelling support of size 2 or 3. These together generate the entire module, hence the ordinary algebra. In particular a new cubic mark is forced although the underlying ordinary continuous P can be generated entirely by linear hats. The distinction is the single shared factor 2, not an incidence change: a product of two doubled hats spends a second factor 2.

## Three archive transfers

[Paired octagon return](https://github.com/eliottcassidy2000/math/blob/375506be312523d06445f77215ade2262a9e7dc0/research/gilbreath_octagon_three_tents_integral_all_degrees_at_two.md) separates degree stopping from prime wall height. [Newton gluing on dependent arithmetic charts](https://github.com/eliottcassidy2000/math/blob/8a2998c7ccc330676ee8535ab6ace5368f85ea2a/research/frobenius_simultaneous_dependent_chambers_newton_gluing_20261214.md) gives the model of triangular, chart-by-chart elimination with a divisibility budget. [Marked torsion and addition-chains](https://github.com/eliottcassidy2000/math/blob/65e2448923ecad8f748b0ae68de9825ec9295e6e/research/transitive_tournament_marked_torsion_logarithmic_addition_chains_20261214.md) gives the square-zero trick for counting genuinely new reads. The continuous mod-two diagonal sector here is not a model of an absolute shtuka.

## Shelling replay

```js
const U=[[1,0,0],[2,1,0],[1,1,0],[0,1,0],[0,1,1],[0,1,2],[0,0,1],[1,0,1]],F=[];
for(const x of [1,-1])for(const y of [1,-1])for(const z of [1,-1]){
 const c=[x,y,z],v=U.map(w=>w.map((a,i)=>a*c[i]).join(","));
 for(let j=0;j<8;j++)F.push([c.join(","),v[j],v[(j+1)%8]]);
}
const edge=(a,b)=>[a,b].sort().join(";"), order=[5],done=new Set(order),V=new Set(F[5]),E=new Set(F[5].map((a,i)=>edge(a,F[5][(i+1)%3])));
const tally=[1,0,0,0];
while(order.length<64){
 let k=-1,M;
 for(let j=0;j<64;j++)if(!done.has(j)){
  let f=F[j],e=f.map((a,i)=>edge(a,f[(i+1)%3])),m=e.map((a,i)=>E.has(a)?i:-1).filter(i=>i>=0);
  if(m.length&&f.every((a,i)=>!V.has(a)||m.includes(i)||m.includes((i+2)%3))&&(m.length<3||order.length===63)){k=j;M=m;break}
 }
 if(k<0)throw Error(order);
 tally[M.length]++;order.push(k);done.add(k);for(let i=0;i<3;i++){V.add(F[k][i]);E.add(edge(F[k][i],F[k][(i+1)%3]));}
}
console.log({order,tally,F0:F[5]});

```
