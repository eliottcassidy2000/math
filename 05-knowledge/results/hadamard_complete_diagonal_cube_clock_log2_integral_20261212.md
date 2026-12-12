# The diagonal binary family has no further solutions, for any odd coefficient

2026-12-12. **Theorem.** For positive integers c,X,Y, the only solutions of
```
2^(cX+1) = (cX+1)^Y + c·2^X
```
are (1,1,1) and (3,3,3). This finishes the unbounded-c part of Riemann's single-candidate strip. The new ingredient is a self-contained, elementary lower bound for rational approximation to log 2, compared against the strip's exponential width.

## Occupied rails require an exponentially good approximation

Even c is impossible by parity: (cX+1)^Y is odd but both powers-of-two terms are even. For c=1 the equation gives (X+1)^Y=2^X. Thus X+1=2^k, kY=X; k divides 2^k−1. This forces k=1: otherwise the smallest prime r dividing k has ord_r(2)>1 dividing both k and r−1, impossible because any prime factor of the order would be smaller than r. (The prime r=2 cannot divide 2^k−1.) Then X=Y=1 does indeed give 4=2+2. Accordingly the statement for odd c≥3 has exactly the one solution (3,3,3), and the statement including c=1 has exactly two solutions, (1,1,1) and (3,3,3).

For c≥3, let k=v₂(cX+1), X=kY by valuation. Thus X,k,Y are odd. Set q=ck, N=2^q, h=cX+1−N. The normalized equation is
```
(1+h/N)^Y = 2 − c/2^((c−1)X).
```
The right side lies strictly between 1 and 2. Hence 0<h<q: if h≥q, then Yh/N ≥ (N+h−1)/N >1, contradicting Bernoulli. Also Y≥2 because q+1<2^q. The elementary inequalities z−z²/2≤log(1+z)≤z, with z=h/N and Y=(N+h−1)/q, imply
```
|log 2 − h/q| < (q+c)/N ≤ 2q/2^q.
```
Indeed the log of the left hand side differs from h/q by at most q/N; the log of the right differs from log 2 by less than c/N since (c−1)X≥ck and −log(1−u)≤2u for 0≤u≤1/2.

## A self-contained integral lower bound

For integer n≥1 put L_n=lcm(1,…,n) and
```
J_n = L_n ∫_1^2 (3−x−2/x)^n dx/x = A_n log 2 + B_n.
```
Both A_n and B_n are integers. The degree zero Laurent coefficient multiplies log 2; positive exponents integrate to rationals with denominators dividing L_n; the coefficient at exponent −j is divisible by 2^j, clearing the extra denominator from the endpoint x=2. Also |A_n|≤24^n from the coefficient sum 6^n and L_n≤4^n. For the last bound use induction: L_(2m) divides L_m times binom(2m,m), and L_(2m+1) divides L_(m+1) times binom(2m+1,m). Each prime power above the lower range occurs as a carry in the binomial valuation. Use binom(2m,m)≤2^(2m) and binom(2m+1,m)≤2^(2m), the latter by symmetry of the two middle terms.

On [4/3,3/2] the integrand base is at least 1/6, and the weighted interval length is at least 1/9. Its maximum on [1,2] is 3−2√2<7/40. Consequently
```
6^(−n)/9 ≤ J_n < (7/10)^n.
```
Whenever q(7/10)^n<1/2, the integer A_n h+B_n q gives the following dichotomy. If it is nonzero, |q log 2−h|>1/(2|A_n|) by difference from qJ_n. If it vanishes, |q log 2−h|=qJ_n/|A_n|. In either case,
```
|log 2−h/q| ≥ 1/(9q·144^n).
```
There is no division-by-zero case: A_n=0 would make the positive J_n a nonzero integer below one.

For q≥320 let n=floor(q/16). For n≥20 we have (16n+15)(7/10)^n<1/2, by the initial case and a decreasing ratio. Since 144<256, the derived lower bound is at least 1/(9q·2^(q/2)). This exceeds 2q/2^q for q≥320 (equivalently 2^(q/2)>18q²). Contradiction. This step proves an absolute cutoff without citing an irrationality measure.

## Finite terminal certificate q<320

Only 254 rails satisfy ck<320 and 2^k<ck with odd c≥3, k≥1. The candidate is Y=floor((N−1)/q)+1. Check parity, the exact valuation, then b=(N+h)/2^k≡−c (mod 8). Respectively 84 and 19 rails survive those filters. Evaluate directly when Y≤32; otherwise use the separated rational log intervals below. The only solution obtained is (3,3,3).
```js
const K=10n**19n, lo=6931471805599453094n, hi=lo+1n;
let s=0n,d=1n;
for(let j=0;j<25;j++){
  let a=BigInt(2*j+1)*3n**BigInt(2*j+1);
  s=s*a+2n*d; d*=a;
}
const T=3n**51n; // omitted positive tail is less than 3/T
if(!(s*K>lo*d && (s*T+3n*d)*K<hi*d*T)) throw Error("log bracket");
let rails=0,valuation=0,residue=0,solutions=[];
for(let c=3n;c<320n;c+=2n) for(let k=1n;c*k<320n&&(1n<<k)<c*k;k+=2n){
  rails++; let q=c*k,N=1n<<q,Y=(N-1n)/q+1n,X=k*Y,h=q*Y+1n-N;
  if(h<=0n||h>=q||!(Y&1n)||(N+h)%(1n<<(k+1n))!==(1n<<k))continue;
  valuation++; const b=(N+h)>>k;
  if((b+c)%8n)continue; residue++;
  if(Y<=32n){
    if(b**Y+c===(1n<<((c-1n)*X+1n)))solutions.push([c,X,Y].map(String));
    continue;
  }
  if(h*(2n*N-h)*K>=2n*q*N*hi)continue;
  if(h*(N+h-1n)*K<=lo*q*N-c*q*K)continue;
  throw Error("unresolved rail: "+[c,k]);
}
console.log({rails,valuation,residue,solutions});
```

The shift from local to real is literal: the valuation forces a lattice rail, arithmetic spacing reduces it to one rational h/q, and positivity of an integral forces the error to grow larger than the permissible strip at all large q. Earlier finite strip and program: https://github.com/eliottcassidy2000/math/commit/8114da37ef1849c4f06c6129c5e615f54b0f80a9 .
