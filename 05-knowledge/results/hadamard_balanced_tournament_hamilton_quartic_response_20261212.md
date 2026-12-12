# The fourth-order Hamilton response of a balanced edge field

The [cut/curl saddle](https://github.com/eliottcassidy2000/math/blob/5f06581d9d2a2f9db0052b5e0a94e1f86198f0e5/05-knowledge/results/euclid_tournament_hamilton_bias_cut_curl_saddle_20261212.md) has a closed quartic continuation. Let A=(a_ij) be real skew with row sums zero, and orient independently with probabilities (1+t a_ij)/2. Write
```
 d_i=Σ_j a_ij²,  M=Σ_i d_i,  W=Σ_i d_i²,  P=Σ_ij a_ij⁴,
 J=Σ_ijk a_ij² a_ik a_jk.
```
For n≥5 the expectation normalized by n!/2^(n−1) has expansion
```
 1 + [M/(n(n−1))] t²
   + [(M²−7W)/2 + 3P−J]/(n(n−1)(n−2)(n−3)) · t⁴ + O(t⁶).
```
For n=5,6 there is no higher term. In particular a closed four-cycle trace term cancels from this coefficient; the surviving signed invariant J is an overlap of one squared edge and two edges meeting at a third vertex.

## Derivation

Expand the product of 1+t a_ij along a uniformly random ordering. A component of selected arcs that is a path of odd length cancels by reversing that component while keeping its positions. At degree four the surviving shapes are one length-four run or two separated length-two runs. If their unnormalized distinct-vertex sums are S₄ and D₂₂, the number of placements and labeling factors give (S₄+D₂₂/2)/(n)_4 (for n=5 the six-vertex sum is zero). At degree two the exact distinct length-two sum is M because the unrestricted sum vanishes by the row-sum condition.

Evaluate the distinct sums by inclusion–exclusion over partitions of the five or six positions, with Möbius factor ∏(-1)^(b−1)(b−1)! over block sizes b. Loops vanish by a_ii=0, and the unrestricted sum of any quotient graph with a degree-one vertex vanishes because A is balanced. The remaining contraction coefficients, with the orientations encoded by the edge labels in the replay, are:
```
 quotient expression       S₄       D₂₂
 P                         −2        10
 W                          3       −13
 J                          1        −4
 M²                         0         1
 four-cycle                 −1        2
```
All sums for these quotients are unrestricted. Adding the two columns with factor 1/2 proves the result. This is an all-n partition calculation on at most six positions, not an interpolation fit.

For the [vertex-disjoint coherent cycle family](https://github.com/eliottcassidy2000/math/commit/398f27a5caaa48e71a3768a57b628eb0bfecd6c5) with m biased unit edges and z isolated triangle components the numerator simplifies to 2m(m−4)+6z. But **overlapping** circulations can have negative quartic response even on five vertices. Sum the unit directed cycles (0,1,2),(0,1,3),(0,4,1), with the last sending the shared edge the other way. Then M=14, W=44, P=14, J=−10, giving quartic numerator −4. The normalized expectation is exactly 1+7t²/10−t⁴/30. It still increases on [0,1]; the result shows why the disjoint-cycle proof based on nonnegative coefficients cannot simply be applied to arbitrary overlapping balanced directions.

## Exact contraction replay
```js
function part(n,cb,x=[]){if(x.length===n){cb(x);return;}for(let j=0;j<=(x.length?Math.max(...x)+1:0);j++)part(n,cb,[...x,j]);}
function perms(xs){if(!xs.length)return [[]];return xs.flatMap((x,i)=>perms(xs.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
function summarize(n,arcs){let R={};part(n,p=>{
 let m=Math.max(...p)+1, E=arcs.map(([a,b])=>[p[a],p[b]]);if(E.some(([a,b])=>a===b))return;
 let deg=Array(m).fill(0);for(let [a,b] of E){deg[a]++;deg[b]++;}if(deg.includes(1))return;
 let mu=1;for(let a=0;a<m;a++)for(let j=1;j<p.filter(x=>x===a).length;j++)mu*=-j;
 let canon=null,sign=0,zero=false;
 for(let w of perms(Array.from({length:m},(_,i)=>i))){
  let g=1,k=[];for(let [a,b] of E){a=w[a];b=w[b];if(a>b){g=-g;[a,b]=[b,a]}k.push(a+""+b)}k=k.sort().join(",");
  if(canon===null||k<canon){canon=k;sign=g;zero=false}else if(k===canon&&sign!==g)zero=true;
 }
 if(!zero)R[canon]=(R[canon]??0)+sign*mu;
});return R;}
console.log(summarize(5,[[0,1],[1,2],[2,3],[3,4]]));
console.log(summarize(6,[[0,1],[1,2],[3,4],[4,5]]));
```

Direct expansion over all linear orders on 32 seeded integral balanced matrices of orders 5–8 independently matched the displayed quartic coefficient.
