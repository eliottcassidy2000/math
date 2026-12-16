# A 599,875-fold clean-prime swap at equal mean

For the eleven shift-30 endpoints, each prime p>335 has a=p−11 compatible residues and is clean. Extend the [factor-pair inverse](https://github.com/eliottcassidy2000/math/blob/fa0af6598fe5e1c001ce958cbfb416d84e5af019/research/gilbreath-clean-tail-equal-mean-prime-pairs-through-ten-thousand.md) with a parametric family. Let a=30n+6 and set b=2(a−1)(2a−6)/5, c=2a, d=2a−6. Then

    (c+d−1)/(cd) = 1/a + 5/(cd) = 1/a + (a−1)/(ab).

So (a,b) and (c,d) have the same single-site survival. With two sites their full-clearance probabilities are 2/(ab) and 2/(cd): the second is (a−1)/5=6n+1 times as large.

At n=99,979 the literal prime swap is

    (2,999,387, 7,196,995,513,511) → (5,998,763, 5,998,757),

with ratio **599,875**. All four primes are certified by trial division below. This is a ratio of two small conditional CRT probabilities and not a claim about prime occurrence. In a longer wheel it prices only the branch with exactly two survivors just before the prime pair.

## Conditional unboundedness

The candidate primes are 30n+17, 720n²+192n+23, 60n+23, and 60n+17. They are primitive irreducible integer polynomials: the linears are nonconstant and primitive, and the primitive quadratic has negative discriminant. Their product has no fixed prime divisor. At n=0 the values 17 and 23 avoid 2,3,5. For any p>5 the product is nonzero mod p by primitivity and has degree five, less than p. Hence [Schinzel and Sierpiński's Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm) implies arbitrarily large n giving literal prime swaps, and therefore unbounded ratios at equal means. The finite witness above is unconditional.

```js
const n=99979,P=[30*n+17,720*n*n+192*n+23,60*n+23,60*n+17]
function prime(q){if(q%2===0)return q===2;for(let d=3;d*d<=q;d+=2)if(q%d===0)return false;return q>1}
if(!P.every(p=>p>335&&prime(p)))throw Error("primality")
const [a,b,c,d]=P.map(p=>BigInt(p-11))
if((a-1n)*(b-1n)*c*d!==(c-1n)*(d-1n)*a*b||a*b!==599875n*c*d)throw Error("ratio")
```
