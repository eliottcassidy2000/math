# Prime-weight nonagon: three independent Gaussian Smith channels

[Fermat's prime-weight law](https://github.com/eliottcassidy2000/math/commit/1d256db50d56492cd78d82a979ff2755eaec1c84) controls a fixed bank of coefficient primes, even with unbounded local moments. Here the bank grows to include **all** primes. Let t be uniform among primes up to X. Put M=log log X, Q(t)=23t²+102t+108, and write ω₍₆₎(a) for the number of distinct prime factors q>3 of a. Then
```
[ (ω₍₆₎(t+3), ω₍₆₎(2t+3), ω₍₆₎(Q(t))) − (M,M,M) ] / √M
  → three independent standard normals.
```
This remains true after conditioning on any fixed reduced progression for t, or on any fixed finite-depth local Smith data of positive limiting probability. It is unconditional; no GRH or simultaneous primality of polynomial values is assumed.

In particular, if E(t) counts the cyclic **prime-power elementary divisors** of the whole critical group, not invariant factors or its minimum number of generators, then
```
(E(t) − 40 − 27 log log X) / √(329 log log X) → N(0,1).
```
The 329 is the squared weight sum 3²+8²+16². This same Gaussian law holds if E counts only elementary divisors of prime order instead of prime-power order.

## Arithmetic of the three channels

For t prime greater than three, [the weighted-prime Smith laws](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9) and [the completed 3-primary case](https://github.com/eliottcassidy2000/math/commit/ec1c8137f170e176d4be9a42ca61969b20b976ae) give the exact identity
```
E(t)=40+3ω₍₆₎(t+3)+8ω₍₆₎(2t+3)+16ω₍₆₎(Q(t)).
```
The fixed 40 comprises thirteen binary factors, sixteen ternary factors, and eleven at the weight prime t itself. For every q>3 the three polynomial conditions are disjoint reduced residue sets because the pairwise resultants have only prime divisors 2 and 3. The first two conditions take one residue each. The quadratic has two or zero except for one at q=13 and q=23. Away from those exceptions its root count is 1+(13|q), from discriminant 36·13.

## Cutoff and moment comparison

Take u=M^(1/4), y=X^(1/u). Each of the polynomial values has O(u) prime divisors greater than y, uniformly, since its absolute size is O(X²). These contribute o(√M) to each count. The proof may also be made inside any fixed reduced progression a mod D: omit q dividing D at a cost O_D(1).

For q≤y, q>3 and q not dividing D, use an independent categorical model across q, with probabilities equal to the three unit residue counts divided by q−1 and with the remaining probability on the zero vector. Its three means and variances are log log y+O_D(1), by Mertens for primes and quadratic progressions modulo 13 (the nonprincipal character term has bounded reciprocal-prime sum). Distinct channels have total covariance O(1), since the single-q covariance is minus the product of the two probabilities. For any fixed linear combination, all cumulants of fixed order at least three are O(log log y): a single bounded categorical increment has cumulants of every fixed positive order bounded by a constant times its nonzero probability. Thus centered and √M-normalized mixed moments of the independent model converge to those of three independent Gaussians, since log log y = M−log u.

Match the prime-weight moments as follows. Fix a raw moment of order k of any linear combination of the truncated packet counts. On expansion, a tuple of coefficient primes reduces to a squarefree modulus d≤y^k. Repeated occurrences at one prime prescribe either the same category or an impossible intersection; any permitted tuple prescribes at most 2^k reduced classes modulo d. CRT with the fixed progression mod D gives the main term of the independent model. For each modulus d, the number of tuples that yield it is bounded in terms of k alone, since d has at most k prime factors. Hence the total error is bounded by a constant (depending on k and the linear combination) times the sum of the maximal prime-progression errors over moduli Dd≤Dy^k. For large X this lies in the range of [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313), so after division by the prime sample size the raw moment error beats every fixed inverse power of log X. Centering and normalizing preserve the comparison. The Gaussian is moment-determinate and linear combinations give the joint limit. The deterministic O(u) omitted count also shows that the variance of E(t) is asymptotic to 329M. Finite-depth conditioning is a union of fixed reduced progressions, each with the same limiting law.

Finally, factors of order q² or more do not change the Gaussian fluctuation. For q≤y, the expected number of q² divisors of the three polynomial values is O(1), by the same averaged prime-progression bound at moduli Dq² and the summable main term O(1/q²) (keep the finitely many exceptional q separately; the other roots are simple). For q>y the deterministic O(u) bound still applies. The prime-order count therefore differs from E(t) by o(√M) in probability. This does not claim a squarefree-value law or tightness of the untruncated number of repeated primes.

## Exact residue replay

Checks all reduced classes at the 166 coefficient primes q>3 below 1000, including the two exceptional quadratic root counts and the failure of the ramified root to lift.

```js
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const Q=t=>23*t*t+102*t+108, pp=Array.from({length:1000},(_,p)=>p).filter(p=>p>3&&prime(p));
function sq(t,p){for(let x=0;x<p;x++)if((x*x-t)%p===0)return true;return false;}
for(const p of pp){
 const count=[0,0,0];
 for(let t=1;t<p;t++){
  const A=[t+3,2*t+3,Q(t)].map(x=>x%p===0);
  if(A.filter(Boolean).length>1)throw Error("packet collision");
  A.forEach((x,j)=>count[j]+=Number(x));
  if(A[2]&&p===13&&Array.from({length:p},(_,j)=>t+j*p).some(z=>Q(z)%(p*p)===0))throw Error("ramification");
 }
 if(count.join()!==[1,1,p===13||p===23?1:sq(13,p)?2:0].join())throw Error("roots");
}

```
