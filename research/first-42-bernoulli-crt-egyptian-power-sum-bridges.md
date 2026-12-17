# Opposite CRT aggregates at 30 and 42, and the next rung at exponent 42

There are two different three-prime CRT cubes within the first 42 positive integers that have a signed Egyptian identity:
```
1/2 + 1/3 + 1/5 − 1/30 = 1
1/2 + 1/3 + 1/7 + 1/42 = 1.
```
Their exact power-sum readouts are −1 at (modulus, exponent)=(30,4) and +1 at (42,6). These are the signs of B₄=−1/30 and B₆=1/42. The relation follows from a shared source of congruences, not a matched decimal number.

For n≥2 and k≥1, put S_k(n)=Σ_(0≤j<n)j^k. Mod p|n it is (n/p) times the field power sum. The field sum is −1 if p−1|k and zero otherwise. For a specified sign ε=±1, S_k(n)≡ε mod n therefore holds exactly when n is squarefree, every p−1|k, and
```
n/p ≡ −ε (mod p)     for every p|n.
```
Equivalently (Σ_(p|n)n/p+ε)/n is an integer. For n≤42 the +1 version forces the sum of the reciprocal prime factors plus 1/n to equal one and gives only 2,6,42. For ε=−1 and composite n≤42, two-factor n=pq is impossible since the larger q would divide p−1. The only three-factor cases are 30 and 42, and only 30 passes. Primes themselves pass the −1 version when p−1 divides k. Thus the negative and positive signatures differ despite both composite examples having three independent Boolean axes: for squarefree n and k a multiple of its unit exponent, x^k is the CRT vector of indicators that x is nonzero on each prime axis.

## Denominator index and numerator are two separate readings

For positive even k, let D_k=∏_(p−1|k)p. The [von Staudt–Clausen denominator rule](https://github.com/flintlib/flint/blob/main/doc/src/algorithms/number-theory/bernoulli.md) says D_k is the reduced denominator of B_k, with
```
D_k B_k ≡ −Σ_(p|D_k) D_k/p ≡ S_k(D_k) mod D_k.
```
The first congruence follows by multiplying the theorem by D_k. For the second, reduce mod each p and use the field power sum (the other terms are multiples of p). This gives an actual transfer between the Bernoulli numerator and the CRT aggregate. Equal denominators by themselves do not equate Bernoulli numerators.

Among the positive even exponents at most 42, the cases with the numerator congruent to +1 or −1 modulo its denominator are exactly:
```
k          2    4    6    8   14   26   34   38    42
D_k        6   30   42   30    6    6    6    6  1806
signed     +    −    +    −    +    +    +    +     +
```
A compact replay enumerates the allowed p≤43 in each even degree and reduces −ΣD/p. It also follows by the elementary Bernoulli recurrence, which was checked independently in exact rational arithmetic.

Exponent 42 produces denominator 1806=42·43, the next rung of the positive Egyptian ladder 2→6→42→1806. When n+1 is prime, the replacement 1/n=1/(n+1)+1/[n(n+1)] proves preservation of the reciprocal identity. Here 43−1=42 and λ(1806)=42. At the next possible rung 1807=13·139, so that particular construction stops. This does not say 1806 is the final primary pseudoperfect number, or that no construction works beyond this rung.

```js
const isPrime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const out=[];
for(let k=2;k<=42;k+=2){
 const P=Array.from({length:k},(_,i)=>i+2).filter(p=>k%(p-1)===0&&isPrime(p));
 const D=P.reduce((x,p)=>x*BigInt(p),1n);
 const r=(( -P.reduce((x,p)=>x+D/BigInt(p),0n))%D+D)%D;
 if(r===1n||r===D-1n)out.push([k,String(D),r===1n?"+":"−"]);
}
if(JSON.stringify(out)!=='[[2,"6","+"],[4,"30","−"],[6,"42","+"],[8,"30","−"],[14,"6","+"],[26,"6","+"],[34,"6","+"],[38,"6","+"],[42,"1806","+"]]')throw Error(out);
```

This proof lane works together with, but does not identify, the reciprocal-deficit topology and heptagon frieze counts in the first-42 survey. The equation at 42 says something about the same marked modulus as it acts on residues; it says nothing about a Mondrian tile count or a uniform bound on prime runs.
