# The smallest single binary Rule 90 ring with a Selfridge-length clock

Start with the [marked-register comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/2430e8d915adfb9c5af918bc0c322303adcd490c/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md), where a 36-cell impulse has period 28, and the [ternary primitive-prime transfer](https://github.com/eliottcassidy2000/math/commit/1e312ce2803683fc6e747a373c40ea39a51fe55a).

**Theorem.** Binary Rule 90 on a cyclic n-cell ring has a state of exact period 9 iff 63 divides n, and a state of exact period 36 iff 252 divides n. The state need not be an impulse. Thus no independent clock is needed if the *spatial* ring is allowed to grow to 252. This produces an exact 36-state autonomous clock, not a claim that one cell directly reads the Selfridge divisor table.

Write n=2^a h with h odd. Over an algebraic closure of F2, the primary decomposition of F2[x]/(x^n−1) is indexed by the h-th roots z with thickness 2^a at each root. Rule 90 is multiplication by f=x+x^−1. At a root where z≠1, f is a unit of the form λ+u with λ=z+z^−1 and u in the local maximal ideal. Its order has odd part ord(λ) and its 2-part divides 2^a by repeated squaring. These conclusions descend to the corresponding irreducible polynomial factors over F2. The root z=1 contributes only nilpotent behavior and does not occur in any periodic state except with its component zero.

A state of exact period 9 or 36 must have some active root with λ of multiplicative order 9: no lcm of proper divisors of 9 yields 9. Substitute x+x^−1 in Φ₉(Y)=Y^6+Y^3+1 and clear x^−6, obtaining
```
P=x^12+x^9+x^8+x^7+x^6+x^5+x^4+x^3+1.
```
Every root of P is a primitive 63rd root. Indeed P divides x^63+1 and is relatively prime to x^9+1 and x^21+1; 9 and 21 are the maximal proper divisors of 63. Every root of P evaluates f to a primitive ninth root. This proves 63|n is necessary and sufficient for period 9: put a nonzero state on any such simple component, or use its socle at higher thickness. Period 36 also requires 4|n by the thickness bound. For sufficiency, activate the same order-nine clock plus a root of Φ₃(x)=x²+x+1, with thickness at least four. At the latter root f−1=Φ₃(x)/x has local valuation one, so the unit component mod Φ₃^4 has period exactly four. If thickness exceeds four, use a state killed by precisely Φ₃^4. The CRT sum of the two marked components has period lcm(9,4)=36.

Exact polynomial check (BigInt bit encoding, coefficients mod 2):
```js
const P=5113n;
const deg=x=>x.toString(2).length-1;
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<BigInt(deg(a)-deg(b));return a}
function gcd(a,b){while(b){const t=rem(a,b);a=b;b=t}return a}
if(rem((1n<<63n)^1n,P)!==0n||gcd((1n<<21n)^1n,P)!==1n||gcd((1n<<9n)^1n,P)!==1n)throw Error('root order');
```

A useful near-miss: the impulse on 21 sites has total period 63, which is divisible by nine, but 21 sites cannot carry a state of exact period nine. With a nonlinear observation one can read phase mod nine from that long orbit; that is a factor clock, not an invariant Rule 90 state of that period. This distinction explains why counting divisors of a period is not a reliable test for minimum autonomous carrier size.
