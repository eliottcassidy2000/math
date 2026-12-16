# Paying one fringe prime: the exact two-variable wheel and singular-series price

In the constant-tail family studied by [the primorial-spine calculation](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md), [Hadamard's factor-two law](https://github.com/eliottcassidy2000/math/blob/290481a678bba6622e05055c747b7cb20fe7ccd0/research/gilbreath-constant-tail-all-length-primorial-shift-law.md), and [the exact small-prime fringe](https://github.com/eliottcassidy2000/math/blob/e467ca0ed14b9493f35185d325329ed15e28a580/research/gilbreath-flat-tail-six-hole-local-wheel.md), write the offsets as 2(t_j+ju), where t=(0,0,2,9,17,17,35,35,...). Let M be the odd primorial through L−6, for L marks. Distinguish the existence of one usable start from the fraction of usable starts.

## Exact two-variable count

At a fringe prime p>L−6, p≤L, write d=L−p and r=6−d. For p>265, the number of pairs (u,x) modulo p for which all L endpoints avoid zero modulo p is exactly
```
                    (r+1)(p−6)+1.
```
Here x is the start in half-offset coordinates (multiply the whole congruence by 2 to get the real start). The zero slope supplies p−5 of these pairs; conditional on an endpoint-compatible pair, its probability is (p−5)/((r+1)(p−6)+1), tending to 1/(r+1). Before screening, its probability was 1/p.

For u=0 the offsets have precisely five values. For each nonzero u the tail leaves r holes, at the missing indices j=d,...,5. A head entry i fills hole j iff u(i−j)=D_i, for D=(35,35,33,26,18,18). For each j the five i≠j give five *distinct rational* slopes: for j=0,...,5 this is checked directly by cross multiplication. The same count works for p>265 since each nonzero difference of cross products has absolute value at most 265. For smaller fringe primes with p>35, replace 5 at a hole by the actual number of distinct slopes after reduction; that gives the exact correction. Thus each hole loses exactly five slopes. Summing starts over all nonzero slopes contributes r(p−6) pairs. The holes can have coincident bad slopes across different j, but that does not change this first moment; those coincidences do matter for admissibility at a specified slope.

Multiplication by M is a bijection at each fringe prime; sampling the multiplier and start uniformly on the fringe CRT product therefore makes the conditional slope distributions at different primes independent. There is no independence assumption about primality in this count.

## Unconditional price in the singular series

Let u0 be the least positive admissible shift (M or 2M), using [the all-prefix result](https://github.com/eliottcassidy2000/math/blob/457f3ed5c38614ac319d8d5c4cd9f5c664c04c25/research/gilbreath-local-primorial-law-all-prefix-lengths.md). For a subset F of the fringe primes, put uF=u0 times the product of F, restricting to choices for which uF is admissible. In particular choosing the whole fringe is always admissible: the shift then contains all odd primes ≤L. Write S(u) for the Hardy–Littlewood singular series of the L endpoints, i.e. the convergent product of (1−ν_p(u)/p)/(1−1/p)^L, with ν_p the number occupied modulo p. Uniformly as L tends to infinity,
```
log(S(uF)/S(u0)) = |F| log L + O(log log L).
```
So the least admissible shift can lose almost a factor L of local weight per fringe prime left unpaid, up to polylogarithmic factors. This is a comparison of products, not an asymptotic for actual prime packets. In particular it does not say to use a larger stride without considering its search cost and the extra composite sites.

Proof: Below the fringe, all counts agree. For a collapsed fringe prime the number of usable starts is p−5; for an uncollapsed, admissible prime it lies in [1,6]. There are at most two fringe primes for large L, so the fringe ratio is bounded above and below by fixed positive constants times L^|F|. If p>L, neither shift is divisible by p and the tail has L−6 distinct residues. Hence any two such series factors have ratio between (1+6/(p−L))^−1 and 1+6/(p−L). For L<p≤2L the logarithms sum to O(log log L): on dyadic blocks 2^j≤p−L<2^{j+1} the [Montgomery–Vaughan short-interval bound](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) gives O(2^j/j) primes for j≥2. For 2L<p≤L² the bound 12/p summed over primes is O(1), by the prime upper bound and dyadic summation. For p>L² compare each product with generic occupancy L. A collision modulo p necessarily involves a head site; hence there are O(L) differences to check per shift. Each difference is nonzero and has logarithm O(L), since both shifts are at most twice the odd primorial through L. Each has O(L/log L) prime factors beyond L², giving O(L²/log L) incidences overall. At most O(1/p) per collision in the log product gives O(1/log L) from these large primes. This proves the claimed error bound.

## Short replay for the rational distinctness step
```js
const D=[35,35,33,26,18,18];
for(let j=0;j<6;j++){
 const I=D.map((_,i)=>i).filter(i=>i!==j);
 for(const i of I)for(const k of I)if(i<k){
   const n=D[i]*(k-j)-D[k]*(i-j);
   if(!n||Math.abs(n)>265) throw Error("rational check");

 }
}
```

For a general fixed head with h entries followed by a constant tail, the same joint count for all sufficiently large fringe primes is (r+1)p−(r+v+I): v is the number of different head/tail residues at zero slope (equal to the rational distinct-value count at large p), and I counts distinct nonzero rational slopes separately at each hole. This also handles [Euler's sixfold example](https://github.com/eliottcassidy2000/math/blob/f9ccf8365be648ea329bdde8a47906ca9148cbde/research/gilbreath-general-constant-tail-fringe-factor-two-not-universal.md) at its marked prime by using actual reduced slope sets; if a head has zero deficit and i=j, that hole is permanently filled and must first be deleted. The same deletion applies when a deficit reduces to zero at a small prime.