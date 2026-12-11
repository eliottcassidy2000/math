# A single marked star repairs the affine-line blind space with exact distance

Start with the blind space of the unmarked affine-line bank in F_p^d, where p is odd and d>=2. In the unique reduced polynomial representation this space is total degree <=p-2. This is the [cyclic-transfer affine-line result](https://github.com/eliottcassidy2000/math/commit/bcffb4818682f9bfcd906c0179d845a9e5e2c36a) for the symmetric Heisenberg coordinates, and its same affine proof works in d dimensions (a line is cut out by d-1 hyperplanes). The marked-moment repair from the seminar can be made into a code: **every supplemental reading can come from one basepoint**, and the full projective star corrects up to floor((3*p^(d-2)-1)/2) arbitrary corruptions of whole directions. This is a claim about the finite profile chart, not a global Kummer descent result.

## The isomorphism is diagonal, not just triangular

Write a residual profile centered at any given a as F(a+x)=sum_(t=0)^(p-2) H_t(x) with H_t homogeneous of degree t. Mark each direction by any fixed representative v. For 1<=j<=p-1, let the reading be M_j(v)=sum_(s in F_p) s^j F(a+s*v). Then
```
                    M_j(v) = -H_(p-1-j)(v).
```
The exponent j+t is positive and at most 2p-3, so the only power with nonzero full-field sum is exactly p-1. No subtraction of any other homogeneous piece is necessary if all supplemental readings share a center. If the true profile is not itself in the blind space, subtract the readings of any fixed representative consistent with the original unmarked bank; the difference is in the blind space.

At degree t, choose v=(1,u) with nonnegative integer digits u and sum(u)<=t. Dehomogenization is an isomorphism to polynomials of total degree <=t in d-1 variables. The basis prod_i binom(u_i,b_i), sum(b_i)<=t, evaluates triangularly on these nodes, with diagonal 1 in any order refining the coordinatewise partial order. Thus one obtains all homogeneous pieces with exactly binom(d+p-2,p-2) supplemental scalar readings, matching the dimension lower bound.

In the **one-basepoint** model, the minimum number of distinct directions is binom(d+p-3,p-2): the highest homogeneous piece needs that many independent evaluations and every direction gives only one. The single nested simplex of degree p-2 attains the direction bound and simultaneously the scalar bound, by taking different orders at different directions. This does not claim the same direction minimum when different basepoints are allowed.

## Exact error tolerance for the full projective star

Use one representative for each projective direction, so the stored readings are, up to nonzero coordinate scales, a separate homogeneous evaluation code at each degree. At degree t>=1 the exact minimum Hamming distance is
```
                        (p-t+1)*p^(d-2).
```
At degree zero the distance is the full star size. Here is a short proof. Let m=d-1 and write pi_j=1+p+...+p^j, with pi_(-1)=0. A nonzero degree-t homogeneous polynomial cuts out at most t*p^(m-1)+pi_(m-2) projective zeros. For m=1 this is the root bound on the projective line. If an entire hyperplane is zero, its form divides the polynomial: on the hyperplane, the reduced polynomial with individual degrees <p vanishes on the whole vector space. Removing that factor leaves degree at most t-1 in the affine chart off the hyperplane, where the elementary finite-grid bound gives at most (t-1)*p^(m-1) zeros. Otherwise count incidences with hyperplanes and induct: the bound is at most (pi_m/pi_(m-1))*(t*p^(m-2)+pi_(m-3)). Since pi_m/pi_(m-1)=p+1/pi_(m-1), this is below t*p^(m-1)+pi_(m-2) for t<=p-2. A product of t distinct hyperplanes in a common pencil attains the zero bound: their pairwise intersection is a common codimension-two subspace. The affine grid bound used here follows by induction on variables, separating where the leading coefficient in the last variable vanishes.

The smallest distance is attained at t=p-2, with value 3*p^(d-2). It is the distance both in individual-scalar Hamming units and in whole-direction blocks: any nonzero piece already has that many nonzero directions, and using only the highest piece attains it in both metrics. Consequently one can uniquely repair any mixture of e erroneous direction blocks and s erased direction blocks when 2e+s<3*p^(d-2), with the boundary sharp as a worst-case guarantee. For p=3,d=3, the full star has 13 directions and distance 9, whereas the noiseless simplex needs just three directions and four marked scalar readings. These are different readout budgets.

### Exact small replay

```js
const ck=x=>{if(!x)throw Error('certificate failed')};
function tuples(n,p){
  if(!n)return [[]];
  return tuples(n-1,p).flatMap(x=>Array.from({length:p},(_,i)=>[...x,i]));
}
const sum=a=>a.reduce((x,y)=>x+y,0);
for(const [p,d] of [[3,2],[3,3],[3,4],[5,2],[7,2]]){
  const V=[];
  for(let k=0;k<d;k++)for(const w of tuples(d-k-1,p))V.push([...Array(k).fill(0),1,...w]);
  const pw=(x,n)=>{let s=1;while(n--)s=s*x%p;return s;};
  for(let t=0;t<=p-2;t++){
    const basis=tuples(d,t+1).filter(x=>sum(x)===t),N=basis.length;
    const E=V.map(v=>basis.map(b=>b.reduce((r,e,i)=>r*pw(v[i],e)%p,1)));
    let best=V.length;
    for(let idx=1;idx<p**N;idx++){
      let x=idx,C=[];for(let j=0;j<N;j++){C.push(x%p);x=Math.floor(x/p);}
      let wt=0;for(const row of E)if(sum(row.map((v,i)=>v*C[i]))%p)wt++;
      best=Math.min(best,wt);
    }
    ck(best===(t===0?V.length:(p-t+1)*p**(d-2)));
    for(let j=1;j<p;j++)ck(sum(Array.from({length:p},(_,s)=>pw(s,t+j)))%p===(j+t===p-1?p-1:0));
  }
}
```

This is separate from the parallel-direction model, where each chosen direction supplies *all* translates. Archive connections: [endpoint Prony](https://github.com/eliottcassidy2000/math/commit/989a4bfca6f09fa7291d332bb91ede12bb93c0fe) separates modes before interpolation; [the binary tournament's visible shell](https://github.com/eliottcassidy2000/math/commit/4311b268a0d3d8d0e38ecc4e329f6b500d4daf6a) isolates exact graded coordinates rather than just a rank bound; [the Jacobian image hyperplane](https://github.com/eliottcassidy2000/math/commit/f9df84555ced8b6b558495754ce6c7d7f4d17586) distinguishes recovering a cokernel from recovering the ambient unknown in full.
