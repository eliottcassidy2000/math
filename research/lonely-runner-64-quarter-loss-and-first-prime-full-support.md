# At least 24 of the 32 odd frequencies survive on every 64-clock

[The exact dyadic determinant tax](https://github.com/eliottcassidy2000/math/blob/f1cf8f80444d22ffddcc51324f5770a157fcbbf2/research/lonely-runner-64-adaptive-cubic-without-small-prime-replay.md) gives a worst-case loss budget of 2^49 after extracting the factor 2^31. The opposite-pair condition also eliminates some entire Frobenius orbits from consideration. Together they improve the universal survival floor from 16 to **24**; this floor is not asserted sharp.

Use the usual antiperiodic sign word at length 64 and its half polynomial F with coefficients ±1 in degrees 0–31. A vanished odd frequency costs a factor of p in the odd norm budget. All vanished frequencies are unions of orbits of size ord_64(p). The full Fourier support contains an opposite pair because the constant Fourier coefficient of the pointwise square of the word is nonzero.

- **p=3,5:** There are two 16-element orbits, exchanged by negation (−1 is not a power of 3 or of 5 mod 64). Losing one leaves no opposite pair. Thus none vanish.
- **p=7:** The four eight-element orbits come in two opposite pairs. If two orbits are lost, the surviving pair must be opposite, so the lost pair is also opposite. The monic polynomial of such a pair is x^16+3x^8+1 or x^16−3x^8+1: group primitive 64th roots by their eighth powers, a negated exponent giving inverse eighth powers, whose sums are ±3 in F₇. Either divisibility requires each of the eight four-sign columns, as a polynomial in t=x^8, to be divisible by t²±3t+1. The quotient has the form u+vt with u,v each ±1 by the endpoints; a middle coefficient v±3u is never ±1 mod 7. Thus at most one orbit is lost.
- **p=11,13,19,29,37,43:** All have order 16 and p^16>2^49. **p=17,23,31,41:** Their orbit sizes are 4,8,2,8 respectively; p raised to 12,16,10,16 respectively exceeds 2^49. Hence each permits at most eight losses. **p≥47:** already 47^9>2^49.

## Stronger finite screens and exact lift

Collect coefficients into residue classes modulo a power of two h; the short columns are sign polynomials H in t=x^h. If q(t) divides t^(32/h)+1, divisibility of F by q(x^h) is equivalent to divisibility of every column by q(t) (compare remainders by residue class mod h). This is the coefficient-space analogue of [short-clock Frobenius decimation](https://github.com/eliottcassidy2000/math/blob/1e12bb756bf7a49a6802df123cad4ab5a6ce47fb/research/gauss-lonely-runner-adaptive-cubic-all-dyadic-clocks.md).

| p | h | Short factors | Max simultaneous factors in any one sign column | Long losses at 64 |
|---:|---:|---|---:|---:|
| 7 | 4 | quadratics | 0 | 0 |
| 17 | 4 | linears | 1 | ≤4 |
| 23 | 4 | quadratics | 0 | 0 |
| 41 | 8 | linears | 0 | 0 |
| 47 | 2 | quadratics | 0 | 0 |

For the quadratic rows the short primitive roots satisfy t^p=−1/t, so the factors are t²−at−1. In the linear rows the short roots already lie in F_p. The exhaustive check below covers only the short sign columns and verifies the displayed factors partition the entire short polynomial. These counts show that **only p=31 can reach eight losses** at length 64: primes p≥71 allow at most seven by the norm, and 53,59,61,67 have order 16. The exact maximum at 31 is not determined here. Four losses at 17 are attained by taking every column equal to the length-eight sign pattern with all coefficients −1 except degree 2, which is +1; its one short root is 10. Each short root lifts to exactly h distinct long roots.

The full support results at p=3,5,7,23,41,47 extend to all dyadic lengths: the short-clock cutoffs in the cited decimation argument are respectively 8,4,16,16,8,32, all divisors of 64. For sign words on a smaller dyadic clock, repeat their half-polynomial pattern by taking G(x)=∑_(j=0)^(h−1) x^j H(x^h) with h=64/N. Any loss in H at a primitive N-th root would produce a loss in G at a primitive 64th root. The short projection then gives full support for longer clocks as well. At these six characteristics no cubic is needed at any odd frequency.

As before, this is a modular clock result, not a fixed universal menu or a claim about the continuous Lonely Runner inequality. A concrete next target is the p=31 short clock, where the 16 quadratic factors can be checked via four-factor products rather than by trusting the norm's upper bound.

## Replay (Node.js)

```js
const cases=[[7,8,2,0],[17,8,1,1],[23,8,2,0],[41,4,1,0],[47,16,2,0]];
let checks=0;
for (const [p,m,degree,expected] of cases) {
  function zero(a,g) {
    if(degree===1){let r=0;for(let j=g.length-1;j>=0;--j)r=(r*a+g[j])%p;return r===0;}
    const h=g.slice();
    for(let j=h.length-1;j>=2;--j){h[j-1]=(h[j-1]+a*h[j])%p;h[j-2]=(h[j-2]+h[j])%p;}
    return h[0]===0&&h[1]===0;
  }
  const cyclo=[1,...Array(m-1).fill(0),1];
  const factors=Array.from({length:p},(_,a)=>a).filter(a=>zero(a,cyclo));
  if(factors.length*degree!==m)throw Error("incomplete factors");
  let max=0;
  for(let mask=0;mask<2**m;++mask){
    const signs=Array.from({length:m},(_,i)=>(mask>>i)&1?1:-1);
    max=Math.max(max,factors.filter(a=>zero(a,signs)).length);
    checks+=factors.length;
  }
  if(max!==expected)throw Error([p,max]);
  console.log(p,factors,max);
}
console.log(checks);
```

The short-column replay checks 528,448 factor/column combinations.
