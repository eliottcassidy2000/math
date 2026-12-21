# A000568's seventh even-order bit reads one gcd-3 edge and a quadratic sign

Continue [Riemann's sixth-bit rule](https://github.com/eliottcassidy2000/math/blob/fa3559a9d75f1500979dea213c054009ff56c174/research/riemann-a000568-sixth-bit-signed-k4-and-first-three-loop.md) and [Lagrange's pair-bank reader](https://github.com/eliottcassidy2000/math/blob/c3c2ca7ad8d08d42a1b0beb7924e39428f9d0a55/research/lagrange-a000568-four-coprime-loops-pair-dictionary.md). This gives a pair-bank computation of the complete normalized residue modulo 128 at even n≥8, without scanning four distinct lengths.

## The four-distinct lane

Let Q count unordered sets of four distinct positive odd lengths summing to n, all pairwise coprime. Let H count those Q sets with χ₂(product)=−1, where χ₂ is +1 at 1,7 mod 8 and −1 at 3,5. Let R count four-distinct sets of total n with just one noncoprime edge, and with that gcd exactly three. The four-distinct contribution to U(n)=A000568(n)/2^(n/2) is
```
16·(−1)^(n/2) Q(n) + 64[H(n)+R(n)]  mod 128.
```
Indeed a distinct quartet has valuation 4+Σ_(i<j)(gcd(l_i,l_j)−1). At cutoff 7 it either has no extra cost or exactly the two-bit cost of one gcd-three edge. The latter contributes 64 independently of its odd denominator. On the coprime lane the inverse odd product equals the product mod 8. The product mod 4 remains (−1)^(n/2), and its remaining mod-eight bit is exactly χ₂(product): the product is (−1)^(n/2) times 5 if χ₂ is negative, or times 1 otherwise. After multiplying by 16 the change is 64 independent of the sign. Both mechanisms are necessary: n=18 has the marked edge in (1,3,5,9); n=20 has both a quadratic sign in (1,3,5,11) and a marked edge in (1,3,7,9). They cancel at n=20, so recording only one gives the wrong seventh bit there.

## Three reads from pair banks

* Q is precisely Lagrange's three-perfect-matching reader. Keep Q mod 8, so equal-sum binomial banks need counts mod 16, not just mod 8.
* For H split Lagrange's coprime-pair divisor bank C_d(m) into C_d^+(m), C_d^−(m) by χ₂(rs). In an unequal-sum pair-of-pairs use C_d^+ C_d^−+C_d^− C_d^+ in the Möbius sum. Subtract the repeated-one overlap only if it was coprime across the pairs **and** its product character is negative. In an equal-sum bank the unordered choice is C_d^+ C_d^−, without a factor two. Divide the resulting exact count by three (or leave it unchanged for parity), since all three matchings see the same character.
* For R use a gcd-exactly-three pair bank D_d(m) and the ordinary gcd-one pair bank C_d(n−m). Sum μ(d)D_d(m)C_d(n−m) over every even m (both roles are distinguished, so no sorting by sum and no balanced case factor). The special pair is the unique marked edge; the four cross-gcd tests reduce to coprimality of the two products. A shared endpoint would have to be 1 by the cross-product test, but the marked pair has both ends divisible by three. Thus there is no overlap subtraction and no division by three.

The graph operation is the old three matching charts, with a *single* new odd edge or an order-eight character on the doubled rail. This keeps the product character instead of mistaking the mod-four cusp sign for a full mod-eight read. Compare the [old half-address common parity check](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) and the [diamond antiperiodicity law](https://github.com/eliottcassidy2000/math/blob/f5d23e6858fbfa8eeadcf3ae5ce951cf9db02c80/research/cauchy-prime-tournament-diamond-necklaces-dyadic-period-law.md), which likewise specify exactly which mark must survive a sign quotient.

## Complete residue algorithm and replay

Six or more cycles are out: at six, baseline 12 minus at most v₂(6!)=4 gives at least 8, and higher even counts have larger lower bounds. Include the two-length lane using the published divisor moments (or directly in one pass, gcd at most 7 for distinct lengths) and the four-length repeated lane in two passes: select a repeated r and an unordered split a+b=n−2r. If a=b<r skip the tuple, so a profile with two distinct repeated values is read only once. A repeated profile's ordinary normalized Burnside weight is evaluated with the odd part of its multiplicity factorials. This yields the complete residue without listing four distinct lengths.

I independently compared the resulting contributions with every normalized Burnside residue at even n=8,…,72, and also checked the four-distinct congruence separately through n=100. The following replay carries out the former check with direct four-set enumeration *only for the reference Q,H,R inputs*, not for the Burnside value on the formula side's two- and repeated-length lanes.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=x=>{x%=128;let y=1;while(x*y%128!==1)y+=2;return y};
const v2=x=>{let v=0;while(x%2n===0n){x/=2n;v++}return v};
const fac=x=>{let r=1n;for(let i=1n;i<=BigInt(x);i++)r*=i;return r};
function B(a){
 let e=a.length*(a.length-2)/2,d=1;
 for(let i=0;i<a.length;i++){
  d=d*a[i]%128;for(let j=0;j<i;j++)e+=gcd(a[i],a[j])-1;
 }
 for(let x of new Set(a)){
  const f=fac(a.filter(y=>y===x).length),v=v2(f);
  e-=v;d=d*Number((f>>BigInt(v))%128n)%128;
 }
 if(e<0)throw Error("out of range");
 return e>=7?0:2**e*inv(d)%128;
}
for(let n=8;n<=72;n+=2){
 let Q=0,H=0,R=0,total=0;
 function rec(rem,lo,a){
   if(!rem){total=(total+B(a))%128;return;}
   for(let j=lo;j<=rem;j+=2) rec(rem-j,j,[...a,j]);
 }
 rec(n,1,[]);
 for(let a=1;4*a<n;a+=2)for(let b=a+2;a+3*b<n;b+=2)
 for(let c=b+2;a+b+2*c<n;c+=2){
  const d=n-a-b-c, a4=[a,b,c,d];let E=0;
  for(let j=0;j<4;j++)for(let i=0;i<j;i++)E+=gcd(a4[i],a4[j])-1;
  if(!E){Q++;if([3,5].includes(a*b*c*d%8))H++;}
  if(E===2)R++;
 }
 let ans=16*((n/2)%2?-1:1)*Q+64*(H+R);
 for(let a=1;2*a<=n;a+=2)ans+=B([a,n-a]);
 for(let r=1;2*r<n;r+=2)for(let a=1;2*a<=n-2*r;a+=2){
   const b=n-2*r-a;
   if(a===b&&a<r)continue;
   ans+=B([r,r,a,b]);
 }
 if((ans%128+128)%128!==total)throw Error(n);
}
```
No claim of a modular form for the whole sequence.
