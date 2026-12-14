# The first nonordinary Pell modulus is a consecutive Fibonacci product

In the [cubic ladder](https://github.com/eliottcassidy2000/math/blob/066588dda45d9d12321e466c2c3a3fa1577d0307/research/erdos_straus_pell_haar_unit_euler_factor_23_20261214.md), seed n=1 has x=m², s=m²+1, and mw=m(m²+2). Its row modulus factors as
```
D = (m³+2m − m²−1)(m³+2m + m²+1).
```
At m=4 this reads **4895=55·89=5·11·89**, from the actual square endpoints 17² and 72². Thus the Pell norm produces consecutive Fibonacci factors F10 and F11, their difference F9=34, and sum F12=144. This is the unique integer m≥2 for which these two positive factors are consecutive Fibonacci numbers: m=2 gives ratio 17/7>2, m=3 gives 43/23 strictly between 5/3 and 2, and m≥5 gives a ratio less than 3/2 from m³+2m>5(m²+1). Every consecutive Fibonacci ratio with distinct terms lies in [3/2,2], and none lies strictly between 5/3 and 2. The numerator-three case exposes 23 as an actual factor, distinct from its role as the discriminant prime of the cubic.

## A sharper certified density interval

For numerator four, the probability that a Haar-random unit has any nonordinary double lies between **0.04017% and 0.04020%**. The [prime-transfer result](https://github.com/eliottcassidy2000/math/blob/ac45ef49da49d8128e1d2463624eb8e01a94d066/research/erdos_straus_pell_tail_actual_primes_20261214.md) carries this to the limiting prime density for Y<p. The event is still double, not first, Type II witnesses. The very first modulus alone gives 1/φ(4895)=1/3520, so its Fibonacci factors account for about 71% of the event probability.

The finite certificate counts 545 parameter rows, using the first 512, 24, 6, 2, and 1 parameters on the cubic, quintic, septic, ninth, and eleventh ladders. Different classes at the same parameter are disjoint. Across parameters, a compatible pair modulo A,B contributes φ(gcd(A,B))/(φ(A)φ(B)). Exact first and second Bonferroni sums, with directed rounding, give a union lower bound of (401771051662096−39683798727)/10¹⁸ and a first-moment upper bound for the finite part of 401771051662641/10¹⁸.

For the omitted tail, odd moduli have φ(D)≥D^(31/32)/2: on prime powers, only primes 3,5,7,11 can reduce the factor below one (monotonicity and 12³²>13³¹), and their worst product is 480/1155^(31/32)>1/2. Since D≥3mY/4, a class at odd ladder index j in the earlier numbering has mass ≤3·4^(−2s) n^(−s), s=31j/32. The dyadic bound ∑_{n≤t}τ(n)≤t(1+log t) gives for cutoff N≥1
```
sum_{n>N} τ(n)n^(−s)
 ≤ 2N^(1−s) [(1+log(2N))/(1−z) + log(2) z/(1−z)²], z=2^(1−s).
```
For j=3,N=512, replace s by 23/8, use z<7/25, 4^(2s)>2800, N^(s−1)>120000 and the bracket doubled <24; the contribution is <72/(2800·120000). For j=5,N=24 use s≥19/4, 4^(2s)≥524288, N^(s−1)>65000 and doubled bracket <28, giving <2.5·10^(−9). For j=7,9,11 use s≥27/4,17/2,21/2 respectively and the same bound, giving in total <10^(−10). All j≥13 contribute <3·10^(−14) by the geometric estimate 6·4^(−24)/(1−4^(−3)), using ζ(s)²<2. The entire residual is <2.2·10^(−7). This uses no assumption of independent rows.

```js
const cuts=[[3,512],[5,24],[7,6],[9,2],[11,1]], m=4, P=[];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function phi(n){let t=n,s=n;for(let p=2;p*p<=t;p+=(p===2?1:2))if(t%p===0){s-=s/p;while(t%p===0)t/=p;}if(t>1)s-=s/t;return s;}
let mean=0n,up=0n, pairs=0n,Q=10n**18n;
for(const [j,N] of cuts)for(let n=1;n<=N;n++){
 const x=16*n;let a=1,b=1;for(let t=1;t<j;t++){if(t&1)a+=x*b;else b+=a;}
 const y=4*n*a*b,D=4*y-1,ph=phi(D),V=[];
 for(let g=1;g<=n;g++)if(n%g===0)V.push((D-4*g*a*a%D)%D);
 P.push({j,n,D,ph,V});
 mean+=Q*BigInt(V.length)/BigInt(ph);up+=(Q*BigInt(V.length)+BigInt(ph)-1n)/BigInt(ph);
}
for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
 const A=P[i],B=P[j],g=gcd(A.D,B.D);let n=0;
 for(const x of A.V)for(const y of B.V)if((x-y)%g===0)n++;
 if(!n)continue;
 const v=Q*BigInt(n)*BigInt(phi(g)),d=BigInt(A.ph)*BigInt(B.ph);pairs+=(v+d-1n)/d;
}

if(960n**32n<=1155n**31n||12n**32n<=13n**31n)throw Error("totient guard");
if(mean!==401771051662096n||up!==401771051662641n||pairs!==39683798727n)throw Error("certificate");
if(mean-pairs<=4017n*10n**11n||up+220000000000n>=402n*10n**12n)throw Error("density interval");
console.log({mean:String(mean),up:String(up),pairs:String(pairs)});

```
