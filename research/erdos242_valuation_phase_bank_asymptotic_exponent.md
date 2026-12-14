# Valuation phases raise the large-bank exponent from 8 to 12667/1008

Use all prime ports q≡3 mod 4, 11≤q≤Y, with the first denominator x=(p+q)/4 on p≡1 mod 840. Read p modulo 176400=4·210², and make the forced divisor F=gcd(x,210²) in the [exact complementary-pair screen](https://github.com/eliottcassidy2000/math/blob/3148ed71cc397874b94cdd6348235e63b4392a12/research/erdos242_seventy_safe_prime_ports_factoring_free_coverage.md). This is a fixed, small valuation refinement: it observes up to two copies of each of 2,3,5,7 and uses no input factorization. The residual proportion of the resulting CRT certificate satisfies
```
miss(Y) ~ C / (log Y)^(12667/1008),    12667/1008 = 12.56646825…
```
for C>0, **taking the prime-input density for each fixed Y first**, then Y→∞. Without the extra exponents, the [parallel large-port result](https://github.com/eliottcassidy2000/math/commit/0e7c399e3e584072d1540685964624fd09a7e5d5) gives exponent 8. Neither exponent counts actual prime failures of the bank, and neither settles Erdős #242.

The finite shared-phase products give:
```
maximum q    named ports   certified relative proportion
83           11            94.5124745781%
263          28            98.8429470949%
839          73            99.7962988351%
2000         153           99.9353862017%
5000         337           99.9821072605%
```
The prior 337-row unrefined certificate was 99.8078502793%. The phase refinement is averaged **after** multiplying conditional residual proportions, not before. The original five rows alone give 85.6091985880% under just this refinement, consistent with the [shared-phase ledger](https://github.com/eliottcassidy2000/math/commit/8ab38a1b81e2cb41573d06074172fef9656e3209) before its extra auxiliary primes.

## The two direct large-port sets, including their overlap

Fix one of the 210 input phases v=1+840t modulo 176400. For each q the seed F depends only on v and q modulo 176400. Its prime copies are squares mod q as before, since each forced prime belongs to {2,3,5,7} and divides (q+1)/4. In the complementary-pair screen let P=log p, R=P−log(4F), and test r or r±P against the exponents of
```
S + j a + k(R−a),     j,k ∈ {−1,0,1},
```
where S is the logged forced quotient set. For an odd P (the nonsquare case), R is odd and S consists of even exponents. Terms with j=k are independent of the guess a. By parity and symmetry these give precisely p∈−S_F or p∈−4F S_F in multiplicative coordinates, where S_F is the divisor-ratio set. Terms with j≠k can certify at most 36|S| possible values of a for each input class: each equation is of degree one or two in the cyclic additive coordinate and has at most two solutions g modulo q−1. Therefore for large q no mixture of the moving tests alone can cover all (q−1)/2 odd guesses. The square input phases formally fail as before. The bound is uniform as F divides the one fixed integer 210².

For large q all coincidences in the two direct sets are the literal rational coincidences, since there are only finitely many possible rational values across F. Write e_ℓ for the exponents of F. In the prime exponent chart S_F is the product of intervals [−e_ℓ,e_ℓ]. Scaling by 4F translates by e_ℓ at odd primes and by e_2+2 at two. Hence the exact eventually certified class count is
```
c(F)=2∏_(ℓ=2,3,5,7)(2e_ℓ+1)
       − max(0,e_2−1)∏_(ℓ=3,5,7)(e_ℓ+1).
```
The last term matters: at valuation two, the original and translated quotient boxes can overlap. Counting them as disjoint gives the wrong logarithmic exponent.

## Average over q classes for a fixed input phase

As q varies over reduced residues with q≡3 mod 4 modulo 176400, the truncated e_ℓ are independent by CRT. At two, P(e_2≥1)=1/2 and P(e_2≥2)=1/4: q≡3 mod 4 leaves (v+q)/4 uniform modulo 4. At an odd ℓ the probabilities are 1/(ℓ−1) and 1/[ℓ(ℓ−1)] because q≡−v modulo ℓ or ℓ² stays a unit. Crucially these counts do not depend on the fixed v. Thus E e_2=3/4, E max(0,e_2−1)=1/4, and E e_3,e_5,e_7=(2/3,3/10,4/21). With prime density 1/2 for q≡3 mod 4, the coefficient of log log Y in Σ c(F)/(q−1) is
```
(5/2)(7/3)(8/5)(29/21) − (1/8)(5/3)(13/10)(25/21)
 = 12667/1008.
```
Mertens in these finitely many fixed progressions gives this main term plus a convergent constant for each v; quadratic terms of the product converge since c(F) is bounded independently of q. Therefore the conditional miss product is asymptotic to C_v(log Y)^(-12667/1008), with each C_v positive. The uniform average over 210 v gives the stated positive constant. The finite phase ledger and the asymptotic prime-port average thus use the same correlated rule without treating the seed gains of different rows as independent.

## Finite replay

In the complementary-pair function use forced divisor F as the second argument, repeat its factors with their multiplicities, and use log(F mod q). The following exact product reproduces the figures:
```js
const g=(a,b)=>b?g(b,a%b):a;
function one(Q,forced){
 const n=Q-1,r=n>>1; let F=forced??g((Q+1)/4,210), root=1,pow,lg;
 for(root=2;root<Q;root++){
  pow=new Int32Array(n);lg=new Int32Array(Q);lg.fill(-1);let x=1,i=0;
  for(;i<n&&lg[x]<0;i++,x=x*root%Q){pow[i]=x;lg[x]=i;}
  if(i===n)break;
 }
 const S=new Set([0]);let rest=F;for(const d of [2,3,5,7])while(rest%d===0){rest/=d;const v=lg[d];if(v&1)throw Error("not square");for(const x of [...S]){S.add((x+v)%n);S.add((x+n-v)%n);}}
 const has=(x)=>S.has((x+3*n)%n);let good=[];
 for(let P=1;P<n;P+=2){
  let yes=true,R=(P-lg[4]-lg[F%Q]+2*n)%n;
  for(let a=1;a<n&&yes;a+=2){
   const bb=(R-a+n)%n;let hit=false;
   for(const e of [r,(r+P)%n,(r+n-P)%n]){
    for(let j=-1;j<=1&&!hit;j++)for(let k=-1;k<=1&&!hit;k++)hit=has(e-j*a-k*bb);
    if(hit)break;
   }
   if(!hit)yes=false;
  }
  if(yes)good.push(pow[P]);
 }
 return {Q,F,root,good:good.sort((a,b)=>a-b)};
}
function prime(n){if(n<=1)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true}

let num=0n,den=210n;
const Q=[];for(let q=11;q<=5000;q+=4)if(prime(q)){Q.push(q);den*=BigInt(q-1)}
const cache=new Map();
for(let t=0;t<210;t++){
 let n=1n;
 for(const q of Q){
  const F=g((1+840*t+q)/4,44100),key=q+":"+F;
  if(!cache.has(key))cache.set(key,one(q,F).good.length);
  n*=BigInt(q-1-cache.get(key));
 }
 num+=n;
}
if((den-num)*1000000000000n/den!==999821072605n)throw Error("shared phase");
```
