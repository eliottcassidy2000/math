# Collision-free CRT thinning is Poisson–binomial, but one collision can spoil it permanently

The [cap-83 wheel calculation](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) gives the exact count recursion after addresses stop colliding. Here the count admits a stronger distributional description, and a literal pair in the 39-site row shows precisely where it fails.

## No collisions: independent for the count, not for the addresses

Start from m fixed live addresses and process only primes q for which the live sites occupy distinct endpoint-compatible residue classes. Let a be the number of allowed CRT residues at q, so a≥m. With j live sites, q removes exactly one with probability j/a. If P(z)=E[z^J] before the prime, the count generating function after it is

    Q(z)=P(z)+(1−z)P′(z)/a.

**This operator preserves real nonpositive zeros.** For simple strictly negative roots r₁<…<r_d of P with positive leading coefficient, Q(r_i) has the sign of P′(r_i). Thus there is a root in every successive interval, and if a>d there is also one to the left of r₁ by the sign at −∞. If a=d the leading degree drops by one and the inner roots suffice. Repeated or zero roots follow by continuity. Applying this to P=z^m proves that after any such bank the survivor count has exactly a *Poisson–binomial* law: the polynomial factors into linear Bernoulli generating functions with parameters in [0,1]. Pad by parameters zero if the degree drops. The original address indicators are not independent: a prime cannot kill two of them.

Consequently, at a fixed mean this count is bounded above in convex order by the ordinary independent-binomial approximation with m equally weighted sites. To see this without a general stochastic-order theorem, average two of the Bernoulli parameters while keeping their sum fixed. Their product rises, adding equal mass to the outcomes 0 and 2 and removing twice that mass from 1. This increases the expectation of any convex function (also after adding the other Bernoulli variables). Iterating the averaging gives the claim. In particular the independent-binomial model is always an **upper bound** on complete clearance in this regime, not just an approximation with bounded total variation.

## One actual colliding pair can stay non-Poisson–binomial forever

Take the two half-offsets 15 and 104 from the cap-83 row with 39 unresolved sites. At q=89 they occupy the same allowed class; there are 78 allowed choices. On this two-site subproblem q=89 kills both together with probability 1/78 and otherwise leaves both alive. Write s=77/78. Now take *any* subsequent bank of primes q>83 collision-free for this pair, without repeats. Set

    u=∏(1−1/a_q),  v=∏(1−2/a_q).

After the bank the mean is 2su and P(two survivors)=sv. A two-count law has a real-rooted probability polynomial exactly when mean²−4 P(two survivors)≥0; with nonnegative coefficients this is equivalent to a Poisson–binomial law. Here the condition is

    v/u² = ∏[1−1/(a_q−1)²] ≤ s.

But there are only eleven protected endpoints, so a_q−1≥q−12. All odd q>83 are at least 89, and even summing over every odd integer in that range gives
    Σ 1/(a_q−1)² ≤ 1/77² + 1/(2·77) < 1/78.
Thus the product is strictly above s, by the elementary bound ∏(1−x_i)≥1−Σx_i. No collision-free tail, however far extended, can put this pair's count back in the real-rooted class. In fact its complete-clearance probability exceeds the corresponding independent binomial, since the difference is P(two survivors)−mean²/4.

The pair claim concerns exactly the q=89 collision followed by collision-free primes, not a statement that intervening additional collision primes cannot alter it. It identifies a precise, persistent loss when a marked collision is replaced by an independent model before the thinning stage. Both statements are about finite CRT wheels and do not imply actual prime occurrences or a Gilbreath proof.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],N=69797929287393764063439298823113n;
const ps=[];for(let j=2;j<=2011;j++)if(ps.every(x=>x*x>j||j%x))ps.push(j);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&ps.filter(q=>q<=83).every(q=>(N+BigInt(2*x))%BigInt(q)));
const pair=[15,104],ok=q=>{const e=new Set(E.map(x=>x%q));return pair[0]%q!==pair[1]%q&&pair.every(x=>!e.has(x%q));};
const a=q=>q-new Set(E.map(x=>x%q)).size;
if(R.length!==39||!pair.every(x=>R.includes(x))||pair[0]%89!==pair[1]%89||E.some(x=>x%89===15)||a(89)!==78)throw Error("pair");
let U=1n,V=1n;for(const q of ps.filter(q=>q>83&&ok(q))){
 const d=BigInt(a(q)-1);U*=d*d-1n;V*=d*d;
}
if(78n*U<=77n*V||78*(2+77)>=2*77*77)throw Error("eventual nonrepair");
```
