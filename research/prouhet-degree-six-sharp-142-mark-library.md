# A sharp 142-mark universal library through degree six

Two disjoint binary switches (within each switch, no common positive and negative positions) suffice with a total of **142 marks**, and fewer cannot suffice. The switches' divided radix jumps are coprime at every integer base b≥2. They can be overlaid in a window of 348 slots. No window minimality is claimed.

## The missing smaller switch

Use the classical size-seven ideal Prouhet–Tarry–Escott pair x and −x, with x = (−50,−38,−13,−7,24,33,51), listed in [Borwein's Prouhet–Tarry–Escott chapter](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3). Translate both by 51. The corresponding positive sites are (1,13,38,44,75,84,102); the negative sites are (101,89,64,58,27,18,0). Moments of degrees 0 through 6 agree, which also follows directly from the three vanishing odd power sums. Let P(x) be their difference polynomial and F(x)=P(x)/(x−1)^7. F(1)=19,399,380. Unlike the smaller product switches, one need not require F to be a product of geometric sums with cross-coprime lengths.

## The large parity switch and its order certificate

Use the product of (x^s−1) for s=(1,23,41,43,47,53,139). The 128 subset sums are distinct and the largest is 347, so all nonzero coefficients are ±1, 64 on each side. The divided polynomial is the product of Φ_l(x) for the six prime lengths l>1.

The test at a prime l is not whether the resultant is a unit. If a prime p divides both F(b) and Φ_l(b), then p divides Res(Φ_l,F). If b=1 mod p, the only possibility is p=l; if b≠1 mod p, b has order l in F_p^× and p≡1 mod l. Hence it is enough to exclude these two classes of prime divisors of the resultant. Exact norms are:

| l | Res(Φ_l,F) | Prime factors mod l |
|---:|---:|---|
| 23 | 1 | none |
| 41 | 409² | 40 |
| 43 | 1 | none |
| 47 | 563² | 46 |
| 53 | 23⁴ | 23 |
| 139 | 22,467,568,297² | 138 |

The larger last norm is harmless for the same reason as the small ones. Consequently the gcd of the *original* two jumps is exactly (b−1)^7 in every integer radix b≥2.

## Lower bound and scope

The [general parity argument](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md) is restated for this case. A universal bank must include a template nonzero at −1; otherwise every radix-two jump retains 3. Since (x−1)^7 divides any template polynomial, its nonzero value at −1 has magnitude at least 128, requiring at least 128 unit marks. One template cannot suffice since its divided jump would have to be constantly ±1 on all integer bases, forcing the disallowed unit representation of (x−1)^7. A second template needs at least seven sites of each sign: the first six power sums determine a multiset of at most six sites via Newton identities. The lower bound is 128+14. This closes the mark-count gap, not the prime-weighted triangle estimate or the minimum length of a writeable window. For a disjoint writeable layout without a slot optimization claim, translate the 103-slot small template past the 348-slot large template; multiplication by a power of b creates no common prime because the latter quotient has constant term 1.

## Standalone exact replay

The determinant below is multiplication by F in Z[x]/Φ_l, so its determinant is the resultant. Fraction-free Bareiss elimination keeps the computation integral; the supplied norm factorizations are checked with literal trial division.

```js
function quotient(A){
 let B=A.map(x=>-x), min=Math.min(...A,...B),max=Math.max(...A,...B);
 let q=Array(max-min+1).fill(0n);for(const x of A)q[x-min]++;for(const x of B)q[x-min]--;
 for(let j=0;j<7;j++){let n=q.length-1;for(let i=n-1;i>=0;i--)q[i]+=q[i+1];if(q.shift()!==0n)throw Error("remainder")}
 return q;
}
function res(q,l){
 const n=l-1;
 const a=Array.from({length:n},()=>Array(n).fill(0n));
 for(let j=0;j<n;j++)q.forEach((x,i)=>{let k=(i+j)%l;if(k<n)a[k][j]+=x;else for(let u=0;u<n;u++)a[u][j]-=x;});
 let t=1n,sgn=1n;
 for(let k=0;k<n-1;k++){
  if(!a[k][k]){let z=k+1;while(z<n&&!a[z][k])z++;if(z===n)return 0n;[a[k],a[z]]=[a[z],a[k]];sgn=-sgn;}
  const v=a[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/t;t=v;
 }
 return a[n-1][n-1]*sgn;
}
const a=[-50,-38,-13,-7,24,33,51];
const q=quotient(a), v=q.reduce((a,b)=>a+b,0n);

const S=[1,23,41,43,47,53,139];
const F=[[],[[409n,2n]],[],[[563n,2n]],[[23n,4n]],[[22467568297n,2n]]];
let U=[0];for(let h of S)U=U.concat(U.map(x=>x+h));
if(new Set(U).size!==128||Math.max(...U)!==347)throw Error("subset sums");
for(let i=0;i<F.length;i++){
 const l=S[i+1];let R=1n;
 for(const [p,e] of F[i]){
  if(p===BigInt(l)||p%BigInt(l)===1n)throw Error("order");
  for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("not prime");
  R*=p**e;
 }
 if(res(q,l)!==R||v%BigInt(l)===0n)throw Error("norm or rational specialization");
}
for(let j=0;j<=6;j++)if(a.reduce((s,x)=>s+BigInt(x)**BigInt(j)-BigInt(-x)**BigInt(j),0n)!==0n)throw Error("moments");

```

## A 362-slot disjoint writable layout

A [parallel construction](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md) independently proves the same 142-mark optimum with a 380-slot shared window. The 348-slot alternative above improves the shared-window upper bound. For a different, disjoint writable layout, take steps (1,23,31,41,47,103,107), at positions 0 through 353, and translate the small template by 259. The 128 subset sums are distinct and none uses any of the 14 translated positions. The last small position is 361, giving a total of 362 slots. This is an upper bound, not a global width census. The additional norms at 31, 103, 107 are respectively 61², 7,454,933², and 166,295,119². The bases of these squares are prime and respectively −1 modulo their corresponding orders. Translation retains universality because the divided large switch has constant term 1.

Using the same replay definitions:
```js
let T=[0];
for(const s of [1,23,31,41,47,103,107])T=T.concat(T.map(u=>u+s));
const W=new Set(T);
if(W.size!==128||Math.max(...T)!==353||a.some(x=>W.has(310+x)||W.has(310-x)))throw Error("writable collision");
for(const [l,p] of [[31,61n],[103,7454933n],[107,166295119n]]){
 if(p%BigInt(l)!==BigInt(l-1)||res(q,l)!==p*p)throw Error("norm");
 for(let j=2n;j*j<=p;j++)if(p%j===0n)throw Error("factor");
}
```
