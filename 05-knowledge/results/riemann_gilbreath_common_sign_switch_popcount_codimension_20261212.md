# The common-sign switch has a sharp Pascal-popcount codimension at every depth

2026-12-12. The [dyadic latency ladder](https://github.com/eliottcassidy2000/math/commit/b17b71b82642d40b6dfa744a87b8f371525c4bec) needs two final midpoint folds at d=2^s−1. The surrounding non-dyadic depths also have a simple law, if both words stay in the same strict signed comparison chambers **until the last row**.

A fully guarded one-point switch at depth d has 2d+2 original half-gaps. It changes the two central gaps by (+2t,−2t), t nonzero, leaving d fixed exterior gaps on each side and preserving gap parity. Call the switch *common-sign up to the last row* if all comparisons used in the first d−1 difference steps on the guarded word are strict and have the same sign for both variants. The final step can change signs, and is the first step where the words agree.

In this class, for every fixed d>=2 the minimum number of independent linear midpoint constraints is exactly

    s(d)=2^popcount(d+1).

At d=1 there are three rather than two. Any packing of such switches with disjoint guarded spans and admissible union therefore has span at least

    c_d k (log k)^((2d+4)/(2d+4−s(d))).

For d=4,5,6 the lower bound is attained within the common-sign class: the sharp exponents are **3/2, 7/5, 2**, respectively. Those conclusions do not bound families in which the integer comparison signs already split before the last row. In fact the unrestricted depth-two example is better than the common-sign bound there.

## Why support equals codimension in this class

Write the midpoint raw gap word as g and the two alternatives as g±t v with v=(1,−1) on the central adjacent gaps and zero elsewhere. On a common strict sign history, taking d−1 differences is linear: use an adjacent-difference matrix D at each level followed by the diagonal comparison-sign matrix of that level. Write L for the product of these d−1 signed steps and one final **unsigned linear** D, before taking its absolute values. The final differences in the two words are Lg±t Lv. Thus exact equality of the final absolute values is equivalent to

    (Lg)_i=0 at every position i where (Lv)_i≠0.

If (Lv)_i=0, there is no final constraint at that position. Every signed first-difference map between successive row spaces is surjective, so its composite L is surjective and the displayed rows yield exactly |support(Lv)| independent equations. All sign assumptions and positivity are strict open conditions around a witness. Translation and nonzero displacement are separate free variables; passing from raw midpoint gaps to the 2d+4 union site coordinates is a rational invertible change after keeping both alternative positions. Hence this really is the codimension of the site-form family, not just a count of repeated readouts.

Mod 2 every diagonal sign is one, and the starting v has polynomial 1+X after translation. So Lv reduces to the coefficients of (1+X)^(d+1), which have support s(d) by the binary factorization. This is a lower bound for every real sign history realized by integer gap words. At d=1 there are no sign choices and the difference of (1,−1) with its zero flanks has three nonzero entries (1,−2,1).

## Signed realization of the modulus-two minimum

In the first two signed steps, choose signs that take the **variation** (1,−1) to (1,2,1), then to (1,1,1,1), with zero flanks. After that the variation is binary: choosing signs to take its adjacent absolute differences makes it evolve by Pascal XOR. For d>=3 the last step is unsigned linear before the absolute fold; it has the same support as the XOR difference of the preceding binary variation. Thus the exact final support is s(d). For d=2, use the positive variation (1,2,1) in the first step and an unsigned final difference to get (1,1,−1,−1), again attaining the required support. This direct construction handles all non-dyadic rows, not just concatenations of dyadic endpoint programs.

Choose a positive midpoint row at depth d−1 whose adjacent comparisons are zero exactly at the nonzero support of Lv, and nonzero at the other positions. This is possible by assigning its adjacent differences and integrating once. Then integrate the prescribed previous signs backward, adding a sufficiently large positive constant at each level. The midpoint comparison magnitudes in those earlier rows are now all large enough that neither perturbation g±t v changes a sign. This realizes the chamber over the integers and gives a nonempty relative open cone of witnesses. The extreme perturbations survive until the last fold (each has a unique propagation path), so earlier equality has not occurred. The two fixed guards of length d enclose the whole change cone, and common material outside is harmless. Scaling the motif lattice clears denominators and makes the union locally admissible at the finitely many required small primes.

## Packing conversion and finite ranks

The lower bound follows from the [affine motif rank law](riemann_admissible_affine_motif_packing_rank_density_law_20261212.md): the full union has 2d+4 sites of rank at most 2d+4−s(d). For fixed depth there are only finitely many signed histories, so a constant fraction of a large packing lies in one such linear family. This argument gives a lower bound, not an automatic equality; a smaller marked subbank can be denser.

For the concrete construction printed below, fill the exterior signs uniformly along each boundary path. At d=4,5,6 the exact site-density calculation is:

| d | signed final variation | densest subset, size/rank | sharp exponent in this class |
|---:|---|---|---:|
| 4 | (1,−1,0,0,1,−1) | 12/8 | 3/2 |
| 5 | (1,0,−1,0,1,0,−1) | 14/10 | 7/5 |
| 6 | (1,−1,1,−1,1,−1,1,−1) | 14/7, tying 16/8 | 2 |

The replay constructs positive integer witnesses and checks the signs, erasure row, and every marked subset by exact BigInt rank. For a set I of site coordinates, if the constraint matrix is A with full row rank s then the space of relations supported on I has dimension s−rank(A restricted to I's complement). Thus the rank of the marked site forms is |I|−s+that complement rank. The affine packing theorem supplies the matching upper bound for each displayed exponent.

This is an exact codimension formula for the common-prehistory mechanism, which includes the two-fold dyadic construction, and a barrier for improving the non-dyadic rows using that mechanism alone. It leaves the unrestricted non-dyadic optimization open: an earlier branch-dependent sign fold can erase constraints before the final layer.

Archive connections:
- [Sierpiński tournament levels](https://github.com/eliottcassidy2000/math/commit/09bb9668ec1833f122a2ab02d68c8b686f20f6d1): count the actual binary support rather than infer a geometric exponent only from ambient dimension.
- [Signed Pascal selector for Artin line confinement](https://github.com/eliottcassidy2000/math/commit/4c89c5dd7da00c039fa397ce055a6806d85aea3a): the same parity description can support different signed realizations, so the marked propagation has to be checked separately.
- [Lee–Yang extremality at the LRC cap](https://github.com/eliottcassidy2000/math/commit/9092fa1a41a750ac054f58d66530f64fdd16aa1e): one restricted sign mechanism can have a sharp barrier without exhausting the original unrestricted optimization.

```js
function lateFold(d, guard=true) {
 const n=2*d+2,t=d;
 const D=v=>v.slice(1).map((x,i)=>x-v[i]);
 let v=Array(n).fill(0);v[t]=1;v[t+1]=-1;
 const S=[];
 for(let i=0;i<d-1;++i){
   const u=D(v), a=u.map(x=>x<0?-1:1);
   if(guard){const lo=d-i-1,hi=d+1;for(let j=0;j<lo;++j)a[j]=a[lo];for(let j=hi+1;j<a.length;++j)a[j]=a[hi];}
   S.push(a);v=u.map((x,j)=>x*a[j]);
 }
 const q=D(v), high=100n;let m=[high];
 for(const x of q)m.push(m.at(-1)+(x===0?2n:0n));
 for(let i=d-2;i>=0;--i){
  const w=[0n];for(let j=0;j<m.length;++j)w.push(w.at(-1)+BigInt(S[i][j])*m[j]);
  const lo=w.reduce((a,b)=>a<b?a:b);m=w.map(x=>x-lo+high);
 }
 let l=m.slice(),r=m.slice();l[t]+=1n;l[t+1]-=1n;r[t]-=1n;r[t+1]+=1n;
 const raw=l.map(String),other=r.map(String);
 for(let i=0;i<d;i++){
   const e=D(l),f=D(r);
   if(i<d-1&&e.some((x,j)=>x*BigInt(S[i][j])<=0n||f[j]*BigInt(S[i][j])<=0n))throw Error("chamber");
   const abs=x=>x<0n?-x:x;l=e.map(abs);r=f.map(abs);
   if((l.join()===r.join())!==(i===d-1))throw Error("erasure");
 }
 let A=Array.from({length:n},(_,i)=>Array.from({length:n+1},(_,j)=>j===i?-1:j===i+1?1:0));
 for(let i=0;i<d;++i) A=A.slice(1).map((row,j)=>row.map((x,h)=>(x-A[j][h])*(i<d-1?S[i][j]:1)));
 A=A.filter((_,i)=>q[i]!==0).map(row=>row.flatMap((x,i)=>i===t+1?[x,x]:[2*x]));
 return {d,raw,other,q,A};
}
function density(A){
 const n=A[0].length,s=A.length;
 const rank=B=>{B=B.map(row=>row.map(BigInt));let r=0;for(let j=0;j<B[0].length&&r<B.length;j++){
  const k=B.findIndex((x,i)=>i>=r&&x[j]);if(k<0)continue;[B[k],B[r]]=[B[r],B[k]];
  for(let i=r+1;i<B.length;i++)if(B[i][j]){const x=B[i][j],p=B[r][j];B[i]=B[i].map((z,h)=>p*z-x*B[r][h]);}
  ++r;
 }return r;};
 let best=[0,1,0];
 for(let mask=1;mask<1<<n;++mask){
  const B=A.map(u=>u.filter((_,i)=>!(mask>>i&1))), t=n-B[0].length, r=t-s+rank(B);
  if(t*best[1]>r*best[0])best=[t,r,mask];
 }
 return best;
}
for(let d=1;d<=6;++d){const x=lateFold(d);console.log(d,x.q,density(x.A),x.raw,x.other);}
```
