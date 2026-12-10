# A regular-core obstruction and sharp small two-orbit port divisors

[Euler's Sylow argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796946869639049) leaves one exponent uncertain for strong tournaments at base-p digit sum two. At the first such order, n=p+1, there is a structural restriction: **no strong one-apex extension of a regular p-vertex core is invisible at every port modulo p**. This holds whether or not the regular core has an automorphism of order p. The smallest p cases also separate: the full exponent fails for every strong board at p=3 and p=5, yet a strong eight-vertex board attains it at p=7. That particular board attains 315, the whole odd part of 8!, simultaneously. [Riemann also found simultaneous saturation at eight](https://github.com/eliottcassidy2000/math/commit/778688a7324d9318c621b638e2a1fb5c9da08404).

## Read the triangle charge at order p+1

Write P_k(T) for the count of ordered k-path covers with empty bins allowed. In the [Grinberg–Stanley Rédei–Berge expansion](https://arxiv.org/abs/2307.05569), specializing to k equal variables gives a monic integer polynomial with exponents n,n−2,…. Its k^(n−2) coefficient is twice the number t(T) of directed triangles, from choosing exactly one odd cycle of length three. At n=p+1 and p>=5, among these powers the only multiple of p−1 is p−1 itself. Summing over k=1,…,p−1 therefore gives
```
 sum_(k=1)^(p−1) P_k(T) = −2t(T) (mod p).
```
In particular p dividing all port counts requires p|t(T). More exactly the whole polynomial must be k^(p+1)−k² mod p: the middle even degrees have distinct non-2 classes mod p−1, and the leading term combines only with the k² term.

Let A=T−v have p vertices, let R be the out-neighbors of v in A, let m=|R|, and write d_A^+(i)=(p−1)/2+e_i. The apex triangles are just the edges into R across its complement. Counting the outdegrees of R shows their number is m(p−m)/2−sum_(i∈R)e_i. Also
```
 2t(A)=p(p²−1)/12 − sum_i e_i².
```
This follows by subtracting the transitive triples counted by their unique source, and using sum e_i=0. Thus for p>=5 invisibility at every port implies the exact score constraint
```
 m² + sum_i e_i² + 2 sum_(i∈R)e_i = 0 (mod p).
```
A regular core has all e_i=0, so 1<=m<=p−1 makes it impossible. More generally with E=sum e_i², one can rule out any core with
```
 m²+E+2 sqrt(m(1−m/p)E) < p,   1<=m<=p−1.
```
Indeed the expression is positive: completing squares gives at least m²−m for m>=2; for m=1 it is an odd integer (E is even) and at least zero. Cauchy–Schwarz applied to the centered indicator of R gives the displayed upper bound. By global reversal, one can use whichever side of the apex is smaller.

At p=3 a regular 3-core is a directed triangle, and each mixed apex has five Hamilton paths, so the full exponent again fails. The obstruction at p=7 cannot be circumvented by a 7-cycle automorphism: if an order-seven automorphism fixed an eighth vertex, its incident arcs to the seven-vertex orbit would all have the same direction, violating strength. The eight-vertex certificate therefore witnesses a genuinely accidental prime divisor.

## Near-regular obstruction at every two-orbit order q+1, q=p^a

Euler's [even central-factorial fingerprint](https://app.slack.com/archives/C0CR5PHT4LR/p1796947028772169) strengthens the modulus from p to q=p^a (p odd), when full v_p((q+1)!) fixed divisibility is assumed. Namely the cover polynomial is congruent coefficientwise to k(k^p−k)^(q/p) modulo q. Its k^(q−1) coefficient is 0 for p>=5 and −q/3 for p=3. The same values modulo q are the baseline 2t(A_reg)=q(q²−1)/12 for a regular q-core: at p=3, divide the factor 3 first and use (q²−1)/4≡−1 mod 3. Therefore for any deletion A, writing e_i against the regular mean as above, the exact necessary congruence is
```
 m² + sum_i e_i² + 2 sum_(i∈R)e_i = 0 (mod q).
```
The regular-core specialization m²=0 mod q is [Kaczynski's concurrent result](https://github.com/eliottcassidy2000/math/blob/527031b074e461f7cd42322fcd8d0ea232505ec0/05-knowledge/results/slack_seminar_path_cover_two_orbit_regular_padding_obstruction.md). Keeping the nonregular scores goes further: for any genuinely mixed apex, (m²+E+2 sqrt(m(1−m/q)E)<q) is impossible at full divisibility, by positivity and Cauchy–Schwarz exactly as above. Hence a bounded one-apex outdegree forces an order-q squared deviation from regularity, even when no exact regular deletion exists. This is a necessary score test, not a sufficient condition.

## Small-order certificate

All 24 labeled strong four-vertex boards fail already at P_1 modulo 3. On six vertices, 3,360 of the 22,320 labeled strong boards have P_1 divisible by 5, but none has all port counts divisible by 5. It suffices to test k=1,…,(p−1)/2, because the cover polynomial at order p+1 is even, periodic modulo p at integer arguments, and vanishes at zero. Every strong six-vertex board is examined by the replay, not inferred from a random search.

The strong eight-vertex board with masks [10,120,35,52,5,145,61,95] has
```
 P_k=k^8+28k^6+154k^4+132k²;
 P_1,…,P_8 = 315,5040,40635,221760,927675,3190320,9435195,24756480.
```
The fixed divisor is exactly 315. For an integer polynomial of degree eight, its values at 0,…,8 determine the fixed divisor by the Newton binomial expansion, and P_0=0. This realizes v_3(8!), v_5(8!), and v_7(8!) at the same strong board. The first-power case at general p+1 without a near-regular deletion remains open here.

## Exact replay
```js

function enumerateBoard(a){
 const n=a.length,N=1<<n,F=N-1;
 const h=new Float64Array(N),dp=new Float64Array(N*n);h[0]=1;
 for(let i=0;i<n;i++){
   if(a[i]>>i&1)throw Error("loop");
   for(let j=i+1;j<n;j++)if((((a[i]>>j)^(a[j]>>i))&1)!==1)throw Error("arc");
   dp[(1<<i)*n+i]=1;
 }
 for(let S=1;S<N;S++)for(let B=S;B;B&=B-1){
  const v=31-Math.clz32(B&-B),x=dp[S*n+v];h[S]+=x;
  for(let Y=a[v]&~S;Y;Y&=Y-1){const m=Y&-Y;dp[(S|m)*n+31-Math.clz32(m)]+=x;}
 }return Array.from(h,BigInt);
}
function strong(a){
 const n=a.length,F=(1<<n)-1;
 const b=a.map((x,i)=>F^x^(1<<i));
 return [a,b].every(L=>{
   let r=1;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(r>>j&1)r|=L[j];
   return r===F;
 });
}
function covers(h,K){
 let a=h,F=h.length-1, out=[h[F]];
 for(let k=2;k<=K;k++){
   a=a.map((_,S)=>{let t=0n;for(let U=S;;U=(U-1)&S){t+=a[U]*h[S^U];if(!U)break;}return t;});
   out.push(a[F]);
 }return out;
}
function exhaust(p){
 const n=p+1, E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let count=0,Hdiv=0,full=0;
 for(let mask=0;mask<2**E.length;mask++){
   const a=Array(n).fill(0);
   E.forEach(([i,j],k)=>{if(mask>>k&1)a[i]|=1<<j;else a[j]|=1<<i;});
   if(!strong(a))continue;count++;
   const h=enumerateBoard(a);
   if(h.at(-1)%BigInt(p))continue;Hdiv++;
   if(covers(h,(p-1)/2).every(x=>x%BigInt(p)===0n))full++;
 }
 return {p,count,Hdiv,full};
}
const masks=[10,120,35,52,5,145,61,95];
const q=covers(enumerateBoard(masks),masks.length),gcd=(a,b)=>b?gcd(b,a%b):a;
const small=[exhaust(3),exhaust(5)],G=q.reduce(gcd,0n);
if(!strong(masks)||G!==315n||small.some(x=>x.full))throw Error("certificate");
console.log({small,q:q.map(String),G:String(G)});

```
