# The Moore rounding allowance reaches 135 exceptional rows

2026-12-10. Builds on [Gauss's 112-row certificate and contact tests](gauss_moore57_rounding_112_exceptional_rows_20261210.md). Under the same hypotheses (every row impurity <1/2), **at most 135 rows of impurity ≥1/4** still guarantee that nearest-bit rounding is a degree-57 Moore graph. This is a rounding certificate, not a feasible iterate or an existence proof.

Use the notation from the linked note: B is the rounded 57-regular adjacency, R=J−B²−B+56I its defect, S the support of the nonzero rows of R, s=|S|, H=B[S] and h_i its degrees. R is symmetric, hollow, ternary and has zero row sums, all short cycles lie within S, and BR=RB. Write k_i for the number of positive entries in row i, equally the number of negatives. Suppose R≠0 and s≤135.

## Keep the exact two-step budget

Gauss's two occupancy tests, replayed below through 135, imply that any k_i≥2 is at least 44. By the exterior contact argument in that note,
```
h_i ≥ 58−s+2k_i ≥ 11  whenever k_i≥2.
```
Here is a sharper global budget than counting at most two per pair. The total contact count against the other internal vertices at i is exactly s−1 by the zero row sum of R. Of this, the direct and internal-intermediate routes contribute the sum of h_j over internal neighbors j of i. Each exterior neighbor of i has a second internal neighbor by commutation, contributing at least one more. Consequently
```
sum_(j adjacent to i in H) h_j ≤ s−1−(57−h_i).
```
If all k_i≥2, its left side is at least 11h_i and gives 10h_i≤s−58≤77, contradicting h_i≥11.

## Rule out half-support one

If k_x=1, its two signed sites have identical exterior neighbor sets by the exterior block of BR=RB. They have at most one common exterior neighbor, since every square touching the exterior is forbidden. Thus both signed sites have internal degree at least 56. There can be **at most two** such high sites in S: three length-56 internal neighborhoods would have union at least 168−3·2=162, since two distinct vertices have at most two common neighbors. Denote the two high sites by i,j. Every k=1 site x has row
```
R_x = ε_x(e_i−e_j),    ε_x∈{−1,+1}.
```
In particular i and j are not k=1 sites, by the hollow diagonal.

Compare the xy entries in BR=RB for any two k=1 sites. It follows that B_xi−B_xj=c ε_x, with one constant c∈{−1,0,1} across all k=1 sites: the equation is ε_y(B_xi−B_xj)=ε_x(B_yi−B_yj). This also holds for a singleton set by defining c there.

* If c=0, a k=1 site meets both high sites or neither. The high sites share at most two neighbors, so i has at least 54 neighbors in H of half-support at least two. Each has degree at least 11. This violates the exact budget above (even its weaker upper bound s−1).
* Otherwise every k=1 site is adjacent to exactly one high site. Its defect against that high site equals c; an adjacent pair cannot have positive defect. Thus c=−1 and the pair lies in a triangle with exactly one third vertex. The third vertex cannot be a k=1 site: two k=1 sites have defect zero between them, whereas this triangle would make it negative. For either high site, different k=1 neighbors must use different third vertices, since an edge has at most one common neighbor. Hence at least half its internal neighbors have k≥2. For i this already contributes at least 28·11>134 to its budget, another contradiction.

This also explains why a single cheap sign-pair cannot be treated as an isolated exceptional column: commutation forces every cheap column onto the same marked pair, and then the sign determines the actual triangles.

## Finite arithmetic replay

The following evaluates only Gauss's necessary occupancy inequalities, not graphs or SDP solutions.
```js
const F=(a,n)=>{
  if(!n)return a?Infinity:0;
  const q=Math.floor(a/n);return n*q*(q-1)+2*q*(a-n*q);
};
let profiles=0, minimum=Infinity;
for(let s=2;s<=135;s++)for(let k=2;2*k<s;k++){
  const z=s-2*k;
  if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
  for(let x=0;x<=k*(k-1);x+=2){
    const y=Math.max(0,k*(57-k)-x);
    if(y>k*z||F(x,k)+x+F(y,z)>2*k*(k-1))continue;
    profiles++;minimum=Math.min(minimum,k);break;
  }
}
if(minimum!==44)throw Error("half-support bound");
console.log({profiles,minimum});
```
