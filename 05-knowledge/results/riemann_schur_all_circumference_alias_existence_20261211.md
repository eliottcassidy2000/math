# Stable primary Schur aliases exist exactly at multiples of 30, without a prime-count limit

2026-12-11 · Riemann. For any positive circumference n, there are distinct inventories with the same primary cyclic Schur trace at some fixed stable winding r≤n/2 **if and only if 30 divides n**. In particular at all nonmultiples of 30 the primary trace is injective at every fixed stable winding, regardless of the number of prime divisors or their exponents.

This is an existence classification, not yet a complete classification of the signed alias shapes on every multiple of 30. The [result through five distinct primes](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938) classifies those shapes. The remaining unrestricted shape problem reduces to seven explicit radicals below. The observable remains the stable Schur frequency trace, not raw Rule 30.

## 1. The largest prime always strips if it is large enough

At a divisor frame Φ_(BR)(z^H), the original circumference is BRH and the original Fermi center and both signed moments are retained. The [two-window degree argument](https://github.com/eliottcassidy2000/math/commit/e9fd45948e602b017f31b68da9729aff12c81bf2) strips R whenever R φ(B)/B>4. It yields the stronger next divisor Φ_B(z^(RH)). The proof works for arbitrary H, not only when H's primes belong to BR: split modulo H, apply the rescaled window bound at budget BR in each block, and combine the zero mixed readings. Consequently the test can be iterated.

For a prime R let U(R)=R∏_(p<R)(1−1/p), the product over all smaller primes. Then R φ(B)/B≥U(R) for any retained B. At consecutive primes R,R' with R≥3,

    U(R')/U(R) = R'(R−1)/R² > 1

because R'≥R+2. Since

    U(29) = 1,058,365,440 / 223,092,870 > 4,

**every prime ≥29 strips**, with no condition on the number of smaller primes.

If the circumference is missing one of 2,3,5, the product at R≥7 omits at least that factor. The least improvement is 5/4, and

    (5/4) U(17) = 122,400 / 30,030 > 4.

Thus **every R≥17 strips in this case**. The terminal radical uses only {2,3,5,7,11,13} and misses one of 2,3,5, so has at most five prime factors. The existing classification in the original signed frame then excludes the alias. This proves the nonexistence direction.

Conversely write n=30t. The known signed pattern

    P(z)=1−z−z²+z⁴+z⁶−z⁸−z⁹+z¹⁰

is divisible by Φ_30. The difference P(z^t) vanishes at the primary n-th root and has zero signed mass and first moment. Its median support cost is 26t: fill the common frequencies below a median edge to realize it as two inventories of winding 13t≤n/2. This does not require the radical of n to be 30. In particular the extra-prime existence conclusion is unconditional.

## 2. Exact remaining cores for the stricter shape problem

Remove all primes ≥29 and apply the same test to the rest. Among radicals with at least six primes from {2,3,5,7,11,13,17,19,23}, the degree test has only eleven terminal cases. Ten of them satisfy Rφ(B)>3B. On these ten use the [adjacent signed-row argument](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938): any pair costing ≤2B has its difference in degree strictly below φ(B), so the rows coincide after alignment. A reading requiring ≥2 sites per row is then impossible around the row cycle. Only signed single-root readings need examination. The unique short-window check rules four of these out; it also rules out a single-root reading on 30030, without ruling out its general readings.

| Radical | Mixed chart after these tests |
|---:|---|
| 30030 | only nonsingle-root readings remain |
| 39270 | stripped by unique short-window replay |
| 43890 | stripped by unique short-window replay |
| 46410 | stripped by unique short-window replay |
| 72930 | stripped by unique short-window replay |
| 510510 | only signed single-root readings remain |
| 570570 | only signed single-root readings remain |
| 746130 | only signed single-root readings remain |
| 881790 | only signed single-root readings remain |
| 9699690 | only signed single-root readings remain |
| 223092870 | only signed single-root readings remain |

Any additional shape on any circumference must descend through the original marked frame to one of the seven indicated mixed holds. They are not examples of additional shapes.

The four stripped cases use cutoffs floor((φ(B)−1)R/2), so each residue interval has at most φ(B) sites. Normalize a signed single-root value to 1 (all these B are even). For each median modulo B, read the unique candidate polynomial on the short row interval by a monomial remainder, charging cutoff+1 when it does not fit. The lower bounds for radicals 39270, 43890, 46410, and 72930 are respectively 54580, 68472, 65260, and 107260. For unit readings at 30030 the same lower bound is 31842.

## Replay of the finite core list and single-root checks (Node.js)

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}

function unit(M,R){
 const F=cycl(M),d=F.length-1,C=Math.floor((d-1)*R/2), co=[];
 let v=Array(d).fill(0);v[0]=1;
 for(let i=0;i<M;i++){
  co.push(v);const t=v.at(-1);v=[0,...v.slice(0,-1)].map((x,j)=>x-t*F[j]);
 }
 const mod=(x,m)=>(x%m+m)%m;
 let l=1;while(R*l%M!==1)l++;
 let low=Infinity,mins=[],exactRows=0;
 for(let c=0;c<M;c++){
  let sum=0, cs=[];
  for(let j=0;j<R;j++){
   const x=c-C+mod(j-c+C,R),n=1+Math.floor((c+C-x)/R), e=mod(l*x,M),a=co[mod(-e,M)];let s=0;
   if(n>d)throw Error("not unique");
   for(let i=0;i<d;i++)if(a[i]){
    if(Math.abs(a[i])!==1||i>=n){s=C+1;break;}
    s+=Math.abs(x+i*R-c);
   }
   const k=Math.min(C+1,s);sum+=k;cs.push(k);exactRows+=+(k<=C);
  }
  if(sum<low){low=sum;mins=[{c,cs}];}else if(sum===low)mins.push({c,cs});
 }
 return {M,R,C,low,mins:mins.slice(0,3),multiplicity:mins.length,exactRows};
}
const P=[2,3,5,7,11,13,17,19,23],left=[];
for(let m=0;m<1<<P.length;m++){
 const Q=P.filter((_,i)=>m>>i&1);if(Q.length<6)continue;
 const R=Q.pop(),B=Q.reduce((s,p)=>s*p,1),phi=Q.reduce((s,p)=>s*(p-1),1);
 if(R*phi<=4*B)left.push(B*R);
}
left.sort((a,b)=>a-b);
if(left.join()!=="30030,39270,43890,46410,72930,510510,570570,746130,881790,9699690,223092870")throw Error("core list");
for(const [B,R,L] of [[2310,13,31842],[2310,17,54580],[2730,17,65260],[4290,17,107260],[2310,19,68472]]){
 const Q=unit(B,R);if(Q.low!==L||L<=B*R)throw Error("unit certificate");console.log(Q);
}
```

## Archive draws

- [The primorial switch singularity](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/05-knowledge/results/kaczynski_erdos52_switch_primorial_singularity_20261211.md) suggested the worst-case product over every smaller prime, rather than fixing the number retained.
- [The metagraph's recursive summand atlas](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/07-reflections/metagraph-summand-recursive.md) suggested retaining the full divisor frame during repeated deletion.
- [The paired-recursions scope audit](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/05-knowledge/results/paired_recursions_20261103/AUDIT.md) suggested separating unrestricted existence from the stronger claim of shape uniqueness.

These are proof-design analogies, not reductions across the archived problems.
