# The third-seam adaptive scan can recover the row for almost no extra reads

[Riemann's random quotient scan](https://github.com/eliottcassidy2000/math/blob/f9fec19d91fe094c1e5495bc82801b0458225e46/research/additive-seam-third-level-random-adaptive-half-query.md) identifies the hidden three-space W=K^perp of a third-cost mask in an expected
```
T(q) = q/8 + 1+7(q−8)/72 + 1+21(q−8)/440.
```
The original reconstruction then spends d+6 further scalar reads for the edited row and covector, where q=2^d. One can reuse the scalar values retained by the scan. For every legal mask with q≥65,536 the improved expected upper bound is
```
T(q) + 69/28 + d·[21d/(q−1) + (q−1)(3/5)^(3d)],
       = (1069/3960)q + 3.30468... + o(1).
```
It remains an upper bound, not optimality; the leading coefficient is unchanged. The algorithm reconstructs exactly and is random only in its cost.

## Reuse the negative reads to find the row

Independently for each membership query, select one of the two named sides uniformly. Membership of the normal in W is determined by the scalar on either side. For a negative normal, the scalar additionally tells which side contains the edited row x: its low baseline is raised by q/4 exactly on the containing side. Keep this linear equation. After W is known, use additional exterior queries only to fill out the span of the stored negatives, costing at most d.

The first scan is a uniformly random order of the q−1 normals. The chance one of its first 3d positions is positive is at most 21d/(q−1). Otherwise its first 3d negatives are a uniform ordered sample without replacement from the q−8 exterior normals. For each proper hyperplane the probability all are in it is at most ((q/2−1)/(q−8))^(3d) ≤ (3/5)^(3d). There are q−1 hyperplanes. If neither exceptional event occurs the stored equations already span the dual. This proves the claimed expected bound on extra row reads.

## Reuse positives to find the edit covector

The three successful membership queries are distinct independent positive normals. Their unordered basis in W is uniform by equivariance of the random coset scans under linear transformations preserving W. Each sampled side was independently fair, so conditional on the basis, K0~Binomial(3,1/2) of those positive scalar reads sampled the side containing x. Once x is known, these K0 saved reads each identify or exclude an edit covector: among normals in W, the high containing-half increment vanishes exactly for the change covector.

For any fixed legal change covector, conditional on K0=k it belongs to the reused candidates with probability k/7 by symmetry. If found, no more queries are needed. Otherwise order the 7−k remaining candidates uniformly, test their containing sides, and infer the last without reading it. Of N candidates the expected cost of this procedure is (N+1)/2−1/N. Averaging the expected extra cost gives
```
E{[ (7−K0)(8−K0)/2 −1 ]/7} = 69/28.
```
The two overhead analyses need not be independent. The stored scalar readings matter: retaining just membership flags would discard the row equations and the covector tests.

## Small exact check of the constant
```js
let W=[1,2,3,4,5,6,7],sum=0,N=0;
for(const a of W)for(const b of W)if(b!==a)for(const c of W)if(![a,b,a^b].includes(c)){
 for(let mask=0;mask<8;mask++){
  const known=[a,b,c].filter((_,i)=>mask>>i&1),rank=7-known.length;
  sum+=known.includes(1)?0:(rank+1)/2-1/rank;N++;
 }
}
if(Math.abs(sum/N-69/28)>1e-12)throw Error([sum,N]);
console.log({scenarios:N,expected:sum/N});
```
