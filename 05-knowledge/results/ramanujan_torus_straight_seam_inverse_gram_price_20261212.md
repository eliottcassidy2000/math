# A straight torus seam minimizes the inverse-Gram price

[Kaczynski's surface repair](https://github.com/eliottcassidy2000/math/commit/d035b59413f7434dad66c9da7b131a40a20fb96c) exhibits the transverse seam forced by a flat but nontrivial torus return. [The packed cycle price](https://github.com/eliottcassidy2000/math/blob/95094109efced94e29a4965f01f79d018f303bcf/05-knowledge/results/ramanujan_nonabelian_long_cycle_packed_walsh_exponent_20261212.md) raised a separate question: can the inverse-Gram probability price prefer a crooked, longer seam? **Not for a homogeneous product with one twist.** A shifted test vector on each ring gives an explicit lower bound against every crooked competitor, not just against other shortest cuts.

## The one-twist product

Let X=C_n × Y with n≥3 and Y a connected d-regular graph. Each cycle edge has weight u>0, each transverse edge weight v>0, and 2u+dv<1. Start with positive signs everywhere except on the same designated wrap edge of each C_n fiber, where the sign is negative. A choice of vertex signs keeps exactly those edges whose sign is the product of the vertex signs. Write G=I+weighted adjacency of the kept graph and F(G)=1^T G^(-1) 1. These are central binary gain constraints. They also model a flat quotient and a central nontrivial return, provided only the central lift adjustments are allowed. For fully free finite-group frames with a flat quotient, the argument below still applies: on any fiber containing multiple quotient classes some edge already fails, and a wholly one-class fiber cannot satisfy its negative return. The straight fixture is attained inside one class.

Set a=1+dv and A=aI+u A(P_n). Removing only the same one edge from each cycle fiber (a straight seam) gives
```
F_straight = |Y| · 1^T A^(-1) 1.
```
This follows from the invariant subspace of vectors constant across Y. It is the exact minimum. For any other configuration, choose a missing cycle edge in every fiber j and let z_j be the cyclic shift of x=A^(-1)1 that puts the endpoints of the path at that missing edge. (Every cycle fiber has a missing edge because its ordered sign product is negative.) Let E_extra be all other missing edges, including every absent transverse edge. Then
```
F(G) − F_straight ≥
    v Σ_(jk in E(Y)) ||z_j − z_k||²
  + 2 Σ_(pq in E_extra) w_pq z_p z_q.
```
Here w is u or v and z_p is the coordinate at vertex p. In particular every extra edge has a uniformly positive marginal lower bound 2 w_pq (min x)^2. With no extra edges, every transverse relation holds; the vertex signs are therefore independent of j up to the common quotient gauge, and the missing cycle edges all align. In the unrestricted binary gain formulation, this identifies all minimizers up to the location of the straight seam and the common sign. For free frames the same equality claim holds on this marked ±1 gain board: all transverse gains are identity and Y is connected, so the frame at each fixed cycle coordinate is independent of j.

### Certificate

All G are positive definite by their row sums of off-diagonal entries. Also x has strictly positive entries: the fixed-point map x→(1−u A(P_n)x)/a is a contraction preserving [0,1/a]^n, and each fixed entry is at least (1−2u/a)/a>0. Use the dual variational identity
```
F(G) = max_z (2·1^T z − z^T G z).
```
The shifted vector has the same sum and the same complete within-fiber path quadratic as the straight optimizer, before accounting for extra missing edges. With all transverse edges included, their quadratic contribution in the straight optimizer is larger by
`v Σ_(jk in E(Y)) (||z_j||²+||z_k||²−2<z_j,z_k>)`,
since all shifted vectors have the same norm. Remove the extra missing edges to gain their two positive off-diagonal terms. This proves the certificate. Any competitor not straight has at least one extra edge: if none is extra, every transverse edge is present and every fiber has exactly one missing cycle edge, hence the preceding equality argument applies.

## Exact flux increment and probability interpretation

Compared to the untwisted full product, the price increment per transverse vertex is
```
Δ_n = −2 s r (1−r^n) / [(1−r)(1+r^(n+1))],
s = 1/(a+2u), r = (sqrt(a²−4u²)−a)/(2u).
```
The untwisted solution is constant s; solve the path recurrence with zero ghost endpoints and sum as for the packed cycle. The positive limiting cost per transverse vertex is −2sr/(1−r). Thus the inverse-Gram interactions alter the surface tension but do not bend the optimal surface in this one-twist product.

For rational feasible matching weights, the Walsh clock realizes these matrices. At the common high bias and threshold of the packed cycle result, the price is theta F(G): the solution of Gx=1 is in [0,1] by contraction, so the common carrier breakpoint satisfies the optimality conditions. Hence the bound controls actual fixed-bank exponents in that model. It is not a claim for spatially varying weights, two independent twists, multiple accepted transports, a simultaneous growing-bank clock limit, or arithmetic descent. On an even rectangular torus one can realize u,v directly using two horizontal and two transverse matchings plus an empty block. Arbitrary products can always use sufficiently small weights and one block per edge.

## Exact replay

At u=v=1/8 take Y=C_m for m=3,4 and n=3,4. Fix one sign and enumerate 37,120 assignments. The straight path vectors have integer numerators (36,32,36) over 49 and (80,72,72,80) over 109. Check the exact quadratic certificate after multiplying by eight times the squared denominator. There are precisely 14 straight ties across the four boards. Cross-axis obstructions under two simultaneous twists remain a separate problem.
```js

let total=0,ties=0,strict=0;
for(const n of [3,4])for(const m of [3,4]){
 const x=n===3?[36,32,36]:[80,72,72,80],N=n*m;
 const bq=8*m*x.reduce((s,a)=>s+a*a,0)+2*m*x.slice(0,-1).reduce((s,a,j)=>s+a*x[j+1],0)+2*m*x.reduce((s,a)=>s+a*a,0);
 for(let t=0;t<2**(N-1);t++){
  const z=[],err=[];
  for(let j=0;j<m;j++){
   const miss=[];
   for(let i=0;i<n;i++){
    const u=j*n+i,v=j*n+(i+1)%n;
    if(((t>>u^t>>v)&1)!==+(i===n-1)) miss.push(i);
   }
   if(!miss.length)throw Error("row parity");
   z.push(x.map((_,i)=>x[(i-miss[0]+n-1)%n]));err.push(miss);
  }
  let actual=0,extra=0,shift=0;
  for(let j=0;j<m;j++)for(let i=0;i<n;i++){
   const a=z[j][i],b=z[j][(i+1)%n],c=z[(j+1)%m][i];
   actual+=8*a*a;
   if(!err[j].includes(i))actual+=2*a*b;
   else if(i!==err[j][0])extra+=2*a*b;
   const u=j*n+i,v=((j+1)%m)*n+i;
   if(((t>>u^t>>v)&1)===0)actual+=2*a*c;else extra+=2*a*c;
   shift+=(a-c)**2;
  }
  if(bq-actual!==extra+shift || bq<actual)throw Error([n,m,t]);
  if(bq===actual)ties++;else strict++;
  total++;
 }
}
return {total,ties,strict};
```
