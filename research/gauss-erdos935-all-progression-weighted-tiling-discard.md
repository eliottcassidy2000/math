# All arithmetic triples give the exact broad-window discard packing

Extend [the consecutive-triple calculation](https://github.com/eliottcassidy2000/math/commit/3cac5c6341d2587cf5e34618a9ae3cab710b996b) using every three-term arithmetic progression of sites. This is a deduction **on the announced height theorem**; it does not verify that theorem. The combinatorial LP below is independent and exact.

Let x_i≥0 and require x_i+λ x_(i+d)+x_(i+2d)≥1 for every admissible d≥1. For 1≤λ≤7/6, the exact minimum of Σ x_i at width k is
```
k=3      1/λ
k=4      2/(1+λ)
k=5      1
k=6      4/(1+λ)
k≥7      k/(2+λ).
```

For k=3,4 use the central one or two sites and their symmetric dual. At width five every triple meets site 2 (using zero-based indexing), while the exterior two consecutive triples with half weight each certify the lower bound. At width six assign 1/(1+λ) at sites 1,2,3,4 and zero at the ends; give each of (0,1,2), (0,2,4), (1,3,5), (3,4,5) dual weight 1/(1+λ). All inequalities and capacities hold.

For width ≥7 the constant primal x_i=1/(2+λ) always works. To certify it, partition into slabs with widths between 7 and 13 (subtract 7 until in range). Within each slab use the table below. A pair (i,d) means the triple (i,i+d,i+2d) and its reflection, each with its own equal weight (count a reflection-fixed triple once). Solve the half-slab site-load equations with right side 1; the certificate below proves all weights positive for 1<λ≤7/6, and the endpoint λ=1 follows by continuity (positive loads bound every weight). Summing capacities over the slab makes total weight exactly its width divided by 2+λ. No search at large width is needed.

```js
const table = [
 [[0,1],[0,2],[1,2],[0,3]],
 [[0,1],[0,2],[1,2],[0,3]],
 [[0,1],[1,2],[2,2],[0,3],[0,4]],
 [[0,1],[2,2],[0,3],[1,3],[0,4]],
 [[0,1],[2,1],[3,2],[0,3],[0,4],[1,4]],
 [[0,1],[0,3],[1,3],[2,3],[0,4],[1,4]],
 [[0,1],[1,1],[3,2],[0,3],[2,3],[0,4],[1,5]]
];
const C=(n,k)=>k<0||k>n?0n:k===0||k===n?1n:C(n-1,k-1)+C(n-1,k);
function det(A){
 const n=A.length,z=Array(n+1).fill(0n);
 function go(k,used,sg,u){
  if(k===n){u.forEach((x,i)=>z[i]+=sg*x);return;}
  for(let j=0;j<n;j++)if(!(used>>j&1)){
   let [a,b]=A[k][j];if(!a&&!b)continue;
   let v=Array(k+2).fill(0n);
   u.forEach((x,i)=>{v[i]+=a*x;v[i+1]+=b*x;});
   let s=0;for(let l=j+1;l<n;l++)s+=used>>l&1;
   go(k+1,used|1<<j,s%2?-sg:sg,v);
  }
 }
 go(0,0,1n,[1n]);return z;
}
for(const [k,es] of table.entries()){
 const n=k+7,q=es.length;
 // Substitute λ=1+z/6 and multiply equations by six.
 const A=Array.from({length:q},(_,j)=>es.map(([i,d])=>{
  const t=[i,i+d,i+2*d],s=t.map(v=>n-1-v);let a=0,b=0;
  for(const v of(t[0]===s[2]?[t]:[t,s]))
   for(let k=0;k<3;k++)if(v[k]===j){a+=6;b+=+(k===1);}
  return [BigInt(a),BigInt(b)];
 }));
 const polys=[det(A),...es.map((_,j)=>det(A.map(r=>r.map((x,i)=>i===j?[6n,0n]:x))))];
 const f=Array.from({length:q},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
 const sign=k<2?-1n:1n;
 for(const p of polys)for(let k=0;k<=q;k++){
  const b=sign*p.reduce((s,x,j)=>s+x*C(k,j)*(f/C(q,j)),0n);
  if(b<0n||(k===q&&b===0n))throw Error([n,k]);
 }
}
```
The last loop checks the exact Bernstein coefficients (times q!) of each Cramer numerator and denominator. Nonnegative coefficients and a positive last coefficient imply strict positivity on 0<z≤1. Thus the result is not dependent on floating-point LP calculations.

## Arithmetic transfer and #935(iii)

For each fixed d, the center-weight bound of [Theorem 15.3](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf) applies after dividing the center and d by their gcd. This is a bounded divisor, since the width is fixed. Simple-prime masses can change only at primes dividing d, costing a bounded factor. The center's retained B_r changes by at most a bounded factor depending on r,d: a valuation dropped through the threshold was itself bounded by r+v_p(d), and the rest lose at most the gcd exponent. Hence the same normalized log-discard constraints apply at every arithmetic triple, with an O(1) error per test.

For r≥3, the [weighted transfer](https://github.com/eliottcassidy2000/math/commit/0b7e0a89c67024612f267f847900d72050e36b20) gives λ=1+cγ_r and target β=c(1+γ_r), all in the certified λ range. At r=12, width k≥7 forces total sitewise discard ≫ n^(0.07066…·k). At width six the exponent is about 0.41495 using all four named triples in the dual. These exponents are sharp for this LP, not for actual arithmetic.

For r=2 take λ=1 and β=χ=5/3−√(5/2), by dropping the nonnegative center bonus in Theorem 15.3 at its optimized parameter. On a fixed block the pooled simple-prime product differs from the sitewise one by at most a width-dependent constant: primes ≥k can hit at most one site. Thus for each k≥7 the powerful fraction in #935(iii) is O_k(n^(−χk/3)). This sharpens the [disjoint-triple consequence](https://github.com/eliottcassidy2000/math/commit/899f5e91b825f34085c522bbd1dfd46ad01efc82) on the same preprint premise whenever k is not divisible by three; at k=6 it agrees. This does not prove the exponent-two upper bound.
