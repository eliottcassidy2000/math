# The one-page fixed-matching extremum already holds for k≥20

If every edge of a finite simple graph lies in exactly one triangle and its matching number is k≥20, then it has at most **3 floor(k²/4)** edges. Up to isolated vertices, equality is the balanced complete bipartite core on k vertices with one private completion vertex on every edge. This makes the [asymptotic fixed-matching theorem](https://github.com/eliottcassidy2000/math/blob/b32874fceb35c6b2734c81006c29861afcd36fab/research/erdos600_cap_one_fixed_matching_number_exact_extremum_20261214.md) effective without triangle removal. The proof is elementary for k≥50 and a short exact recursion handles 20≤k<50. It does not determine the least threshold and does not apply to the fixed-order problem.

## A local degree bound in place of triangle removal

Let a one-page graph H have q vertices and e edges. An outside vertex touches at most one vertex of any named triangle, so each triangle has sum of degrees at most q+3. Each vertex lies in exactly d(v)/2 triangles, and there are e/3 triangles. Consequently
```
Σ d(v)² ≤ (2e/3)(q+3),      e ≤ q(q+3)/6.
```
The last step is Cauchy–Schwarz. At q=41 the multiple-of-three upper e=300 is impossible: degrees are even, and their square sum at total degree 600 is minimized by 28 degrees 14 and 13 degrees 16, giving 8816>8800. Thus there are at most 99 triangles on 41 vertices. As in the base proof, an induced subgraph, even with some edges in zero triangles, has at most M(q)=floor(q²/4) edges except M(3)=3: when it contains a triangle, delete the triangle and at most one incident edge per outside vertex, then induct. For q≥7 the inequality is strict if there is a triangle.

## Tutte components and the range k≥50

Use the base proof's Tutte–Berge set A with a=|A| and s=k−a=Σ s_i, where s_i=floor(q_i/2) for each nonsingleton component of G−A of size q_i. Triangles with two or more vertices of A use distinct edges inside A. Each other triangle belongs to one component, contains an internal edge of that component, and has at most one vertex in A. In particular e/3≤M(a)+s²+2s, which for 1≤s≤k/4 is strictly below floor(k²/4) once k≥50 by the base proof's explicit inequality.

For s≥k/4, call a component small if s_i<12. Put x=Σ s_i over the other components. Since M(2s_i+1)≤12s_i for the small ones, their triangles with at most one A vertex cost at most 12(s−x) triangles. Retain only the triangles with at most one vertex in A that are assigned to the large components. They form a one-page graph on at most q=a+(25/12)x vertices, because every large component contributes ≤2s_i+1≤(25/12)s_i. The degree bound gives
```
e ≤ 3a²/4+9/4 + 36(s−x) + q(q+3)/6.
```
Here 9/4 safely covers M(3); the other A cases need no correction. The right side is convex in x∈[0,s], so test x=0,s. At each endpoint it is convex in s∈[k/4,k], so test s=k/4,k. The resulting bounds are:
```
x=0, s=k/4 : (99/192)k²+(75/8)k+9/4
x=0, s=k   : 36k+9/4
x=s, s=k/4 : [27/64+(61/48)²/6]k²+(61/96)k+9/4
x=s, s=k   : (625/864)k²+(25/24)k+9/4 .
```
Each is below 3k²/4−3/4 at k=50 and stays below for k≥50, by the displayed quadratics. Thus no extremizer has s>0.

## Exact check for 20≤k<50

For each fixed a and component contribution v=s_i≥1, let q=a+2v+1. Count only triangles of that component with at most one vertex in A. They are bounded by M(2v+1) by the internal-edge charge. On their own they form a one-page graph on at most q vertices (pad with isolates), so are also bounded by floor(M(q)/3) and floor(q(q+3)/18), the latter improved to 99 at q=41. Take the minimum as fee(a,v). The maximum possible sum of these fees over partitions of s is the exact integer recurrence
```
D_a(0)=0,     D_a(s)=max_(1≤v≤s) [D_a(s−v)+fee(a,v)] .
```
Add M(a) for A-owned triangles. The replay verifies M(a)+D_a(k−a)<floor(k²/4) simultaneously for every 0≤a<k and 20≤k<50. At k=20 the largest bound is 99, so the 41-vertex parity check is what certifies the endpoint here. For s=0 use the original equality argument: the A core attains Mantel, and every cross-vertex is the private witness for exactly one core edge. The balanced completion has a matching of size k by Hall, as in the base proof.

```js
const M=q=>q===3?3:Math.floor(q*q/4);
const ans=[];
for(let k=3;k<50;k++){
 let max=-1;
 for(let a=0;a<k;a++){
  let s=k-a,dp=[0];
  for(let j=1;j<=s;j++){
   dp[j]=0;
   for(let v=1;v<=j;v++){
    const q=a+2*v+1;
    const fee=Math.min(M(2*v+1),(q===41?99:Math.floor(q*(q+3)/18)),Math.floor(M(q)/3));
    dp[j]=Math.max(dp[j],dp[j-v]+fee);
   }
  }
  max=Math.max(max,M(a)+dp[s]);
 }
 ans.push([k,max,Math.floor(k*k/4)]);
}
for(const [k,upper,target] of ans)if(k>=20&&upper>=target)throw Error([k,upper,target]);
```

## Structural draws

- [Rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): retain the witness fiber, rather than bounding only the number of outside vertices.
- [Finite four-site packing ledger](https://github.com/eliottcassidy2000/math/blob/ff6680828e32bba4c8644a9dd94b4eabb694a2ef/research/erdos600_square_root_edge_packing_blowup_correction_erdos_20261214.md): assign triangles their actual paid edge before applying global bounds.
- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md) motivates minimizing cost within each fixed component type before gluing by a partition recurrence.
