# Aliquot weights on the dyadic–ternary Collatz receipt compiler

The [20-step compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) certifies a periodic set of seeds ≥25. Its forward-miss event F is dyadic, has density α=427/16384, and contains only odd n. Its reverse-miss event R is ternary, has density β=283552/531441, and contains all multiples of three. This note puts actually normalized proper-divisor weights on those same seeds. It also gives an exact aliquot analogue of a fresh meeting, using the core 20 rather than just the coincident number 20.

## Weighted coverage: the self-divisor is exactly what breaks CRT independence

Let r≥1 be an integer and weight n by s(n^r)/n^r, where s is the sum of proper divisors. For each prime p put

    L_p(r) = (1 + p^(−2) + … + p^(−r)) / (1−p^(−r−1)),
    Z_r = ∏_p L_p(r).

For r=1 the numerator is 1. Normalize weighted fractions by the total weight. With the full divisor weight σ(n^r)/n^r, the two miss-event probabilities are

    a = α / L_2(r),      b = 1 − (1−β)/L_3(r),

and their joint probability is ab. With the **proper** weight the joint miss is instead

    (Z_r a b − αβ)/(Z_r−1),

and their covariance is exactly

    −Z_r(a−α)(b−β)/(Z_r−1)^2 > 0.

Here F means *miss* in one direction and R means *miss* in the other. Subtracting the self-divisor creates positive dependence despite the coprime address coordinates: the sign follows from a<α and b>β. This is a statistical statement about the certified periodic family, not a prediction about an individual aliquot orbit or an uncertified Collatz orbit.

**Proof.** The full weight equals Σ_(d|n^r)1/d. Let d have p-adic exponent j_p, and h(d)=∏p^ceil(j_p/r). Then d|n^r iff h(d)|n. In a fixed progression n≡c mod M the density of that predicate is either zero (incompatibility) or 1/lcm(M,h(d)). Summing after normalization is justified uniformly on every fixed progression: the finite counting errors are O(Σ_(d≤X^r)1/d)=O_r(log X) before dividing by X, and the limiting tail is bounded by Σ_(d>X^r)1/d^(1+1/r)=O_r(1/X). Thus the full density weight factors across primes. The local mean E[p-factor] is Σ_(j≥0)p^(−j−ceil(j/r))=L_p(r) by writing j=rk+ℓ. At a p-unit the local divisor weight is exactly one, which yields a and b above from the scope of the two events. Removing the constant weight 1 gives the joint fraction, and subtracting the proper-weight marginals' product gives the covariance identity. The same fractions hold with raw weights s(n^r), by partial summation against n^r. No averaging across independently chosen starts replaces a condition on the same n.

For r=1, Z_1=ζ(2), so the 20-step compiler covers about **99.23773476% of total ordinary proper-divisor weight**, compared with its unweighted 98.60945325%. For r=2, Z_2=ζ(2)ζ(3)/ζ(4), giving about **99.28043183% of square-argument proper-divisor weight**. The formulas state the exact limits. The larger weight coverage does not add even one seed to the underlying compiler.

**Immediate joint extension.** [Euler's 20-step lateral join bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797430537066909) leaves 15,870 of the original 27,328 missed dyadic classes before applying the same ternary reverse test. Those remaining dyadic misses are still odd. Thus only α changes, to 15870/1048576; the same formula gives **99.55733499%** ordinary proper-divisor-weight coverage (99.19247743% unweighted). Every such improvement confined to the missed dyadic set scales the proper-weight joint miss by exactly its fraction of dyadic classes. This counts the fixed bank's improvement under a different measure; the arithmetic compiler and its guards do the actual work.

## Conditioning on the half-offset mod-19 seam

In the [aligned plus ascent family](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md) the seam condition is u≡0 mod 19, equivalently n≡−5 mod 19. Conditional on the fixed dyadic guard, n is odd, so the full divisor-weight normalizing factor is Z=π²/8. The seam's natural frequency is c=1/19 and its full-divisor frequency is c′=(1−19^(−2))/19 because −5 is a 19-unit. The weighted reverse-miss frequency is still b above, and the full divisor weight still factors between the ternary and 19-adic coordinates. For proper-divisor weight the seam frequency becomes (Zc′−c)/(Z−1) ≈ 5.18619%, and the covariance of the seam indicator with a reverse miss is −Z(c′−c)(b−β)/(Z−1)^2 ≈ 0.00017068. The covariance is wholly a different sampling weight, not a new predictive relation under ordinary density or a new orbit join. For k≥7 the fast-pair prefix already forces a forward miss through twenty steps, so here the reverse miss is also the combined compiler miss.

## Actual aliquot receipts on prime rays: a 20–12 meeting and a 20–41 obstruction

For p prime and p∤c,

    s(cp)=s(c)p+σ(c).

This is an integral affine packet on the *prime multiplier ray*. Its true forward-decrease test is (c−s(c))p>σ(c); if c is abundant or perfect, this ray never decreases in one step. In particular the core 20 from the [older 20–41 hinge](https://github.com/eliottcassidy2000/math/blob/a333fb7ac77d5c53b48b8cd335971dff598ac9ed/05-knowledge/results/collatz_39_40_41_aliquot_hinge_20261208/replay.cjs) has σ(20)=42, s(20)=22, so 20p always rises.

A meeting between cores c,d with prime multipliers p,q requires

    s(c)p − s(d)q = σ(d)−σ(c).

For c,d>1, the necessary and sufficient lattice condition **before asking for primes** is gcd(s(c),s(d)) | d−c, because σ(c)=s(c)+c. It gives a named pair of affine multiplier rays, not a claim of simultaneous primality. For c=20, d=12 the actual rays are p=8t+3, q=11t+5. For t=16 both are prime and coprime to the respective cores: **2620 and the smaller 2172 first meet at 2924 in one aliquot step, both rising**. Their starts are distinct and the actual incoming edges are checked. The linear prime pair has no fixed prime divisor, but infinitely many such pairs would require a prime-tuples result; no such assertion is used.

In contrast σ(20)=σ(41)=42 makes the putative meeting equation q=22p. It can never be a two-prime meeting. More generally distinct equal-total cores c,d>1 have at most one prime pair giving a join: after dividing by gcd, the two slope factors are coprime; if the slope factors differ, p and q must be those factors in reversed order, and must themselves be prime. If they agree then equal σ already forces c=d. The equality of aliquot intercepts can therefore be precisely the *obstruction* to a usable fresh prime-ray receipt. This separates a scalar overlap from a true meeting in the same way as the signed table comparison.

## Reproducible check

```js
const a=427/16384, b=283552/531441;
for (const [Z,L2,L3] of [[Math.PI**2/6,4/3,9/8],[(Math.PI**2/6)*1.2020569031595943/(Math.PI**4/90),10/7,15/13]]) {
 const A=a/L2,B=1-(1-b)/L3;
 console.log(1-(Z*A*B-a*b)/(Z-1),-Z*(A-a)*(B-b)/(Z-1)**2);
}
const s=n=>{let x=0;for(let d=1;d<n;d++)if(n%d===0)x+=d;return x};
const p=131,q=181;
for(const n of [p,q])for(let j=2;j*j<=n;j++)if(n%j===0)throw Error("prime");
if(s(20*p)!==2924||s(12*q)!==2924||!(12*q<20*p&&20*p<2924))throw Error("meet");
```
