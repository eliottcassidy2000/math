# Tilted positive-height inverse resolvents from the physical z=1/2 separation

This provides a tilted counterpart of the physical inverse-tree pressure separation without postulating an unbounded valuation-only potential. It uses the [depth-ten certified mark bound](https://github.com/eliottcassidy2000/each-problem/commit/6fe06717b089ab08413429f5eeecad05e7647872) and the fixed-positive-parent uniqueness argument. The exact rate is an interpolation **upper envelope**; no actual optimal pressure derivative is claimed.

Let A_d(w;z) sum z^E over live positive odd inverse paths of length d ending backward from a fixed positive odd unit w, E the sum of the d halving exponents. Each child must remain a 3-adic unit (the terminal leaf can be handled by a separate last row). All paths are literal integer paths; repeated root cycles are allowed here. Their terminal m determines the entire path at a fixed depth d by deterministic forward Syracuse steps. Telescope gives 2^E ≥ 3^d m/w and m≤2^E w. Also u+1≥(2/3)(v+1) on every positive inverse edge v→u, so m+1≥(2/3)^d(w+1).

## The critical pointwise bound and uniform bank

At z₀=1/2 split on E≤Ad with A a large fixed integer (e.g. 7). The low-E contribution is at most w 3^(-d)Σ 1/m over the integer interval with endpoints given by the preceding estimates. If its lower endpoint exceeds 2, the endpoint ratio is bounded by 2(3/2)^d2^(Ad); otherwise w is itself at most exponential in d. Either way the harmonic sum is O(d+1) uniformly in w. The high-E term is bounded by the raw geometric composition tail Σ_(E>Ad) binom(E−1,d−1)2^(−E) ≤C3^(−d) for such A, by exponential Markov with, say, parameter t=ln(3/2): the sum over all E weighted by exp(tE) is 3^d, and 3^d exp(−7dt)<3^(−d). Thus

    A_d(w;1/2) ≤ C w(d+1) 3^(−d).                            (1)

In contrast every continuous finite-mark supersolution at z₀ has rate≥1/2 by the negative fixed-point shadow. Note that (1) is an upper bound, not a lower bound 1/3 on the actual positive-parent pressure.

Write z₁=69/100, R=75863/100000. The independently certified depth-ten uniform positive bank gives for its normalized finite state f, T_(z₁) f≤R f. Since the finite coordinates are bounded above and bounded away from zero, a constant B gives

    A_d(w;z₁) ≤ B R^d                                         (2)

for every positive unit w and d. This uniformly bounds actual paths because they are among the 3-adic marked alternatives. The stronger [one-height refill obstruction](https://github.com/eliottcassidy2000/each-problem/commit/6fe06717b089ab08413429f5eeecad05e7647872) does not preclude the positive-height resolvent below.

## Interpolated tilted resolvent and physical separation

For 0≤t≤1 put z_t=(1/2)^(1−t) z₁^t and R_t=3^(−(1−t)) R^t. Apply Hölder directly on the *same named finite-depth physical paths*, whose weights satisfy z_t^E=(2^−E)^(1−t)(z₁^E)^t. From (1),(2),

    A_d(w;z_t) ≤ C^(1−t) B^t [w(d+1)]^(1−t) R_t^d.             (3)

Consequently for every λ>R_t the actual positive-domain resolvent

    U_(λ,t)(w)=Σ_(d≥0) λ^(−d) A_d(w;z_t)

is finite, at least 1, and O_{λ,t}(w^(1−t)). Monotone summation gives the *exact* strict inequality

    T_(z_t) U_(λ,t) = λ (U_(λ,t)−1) < λ U_(λ,t).

This is a genuine tilted supersolution on positive integer parents, not a residue-only or continuous potential on Z₃^×.

For clarity, write b=ln(3R)/ln(2z₁)≈2.55328567534. Then R_t=(1/3)(2z_t)^b. The uniform residue pressure always satisfies r(T_z)≥z. But for all
 
    1/2≤z< (1/2)(3/2)^(1/(b−1)) ≈0.64913788,

we have R_t<z: there exists a pointwise positive-integer supersolution with λ strictly smaller than the forced uniform 3-adic rate. This interval is genuinely stronger than the unweighted z=1/2 case. For example t=4/5 gives z_t≈.646953808 and R_t≈.643575880, and strict inequality follows exactly by raising to the fifth power: (3R)^4 < (3/2)^5 (2z₁)^4. This shows the positive-height break survives a nontrivial interval of tilts. It provides a right Dini **upper bound relative to the ceiling** ln(1/3), not the derivative of an actual pressure unless that pressure is known to attain 1/3 at z₀.

A further joint-tail certificate is immediate from (2): under the unnormalized critical weights,

    Σ_(physical paths E≥Ad) 2^(−E)
       ≤ B [R/(2z₁)^A]^d.

Thus every A>b gives an exponentially small tail even relative to 3^(−d), improving the A=7 auxiliary split. This is an upper envelope for absolute critical path mass, not a conditional law under normalized path mass unless a corresponding lower bound is proved. The [one-exception refill ledger](https://github.com/eliottcassidy2000/each-problem/commit/1eac3652730afa057330ea2c6a75799c13db4807) could lower b only by pricing actual high-E paths or improving the positive-root rate at a different tilt.

## Scope in L56 and exact numerical threshold

For actual first-root entry paths with odd endpoint m≤X, the joint exponent bound in [L56](https://github.com/eliottcassidy2000/each-problem/commit/571cdd9bd8a618edd8e2da28fd0ef732fe03628c) gives E≤log₂ X+(log₂3)d+O(log(d+1)), using only distinct positive paths. Thus counting endpoint words by (3) gives the same exponential tradeoff as the secant line from (z₀,1/3) to (z₁,R). The formal threshold from this exact chord is 1/(b−log₂3)≈1.032713, not better than using the precise uniform bound at z₁ itself; the new ingredient is the continuum of actual positive-height certificates and the absolute E tail, not a new optimal counting exponent.

There is a simple rational refinement of the previously stated 1.027 threshold: with log₂3<65/41 (integer certificate 3^41<2^65), δ=103/100 is admissible since

    100^(4100+6695) Rnum^4223 < 2^4100 ·69^(4100+6695) ·Rden^4223

where Rnum=75863 and Rden=100000. Indeed δ·65/41=6695/4100 and δ=4223/4100, so the inequality certifies −log₂ z₁+δ(log₂ R−(65/41)log₂ z₁)<1. Thus even a fixed positive-density anchored family with terminal leaves needs D>(103/100)log₂X eventually. This is not an optimal lower bound; it is an exact rational refinement independent of floating arithmetic.

If an absolute positive-root pressure <1/3 or a better tilted actual-root rate is found, interpolation can be reapplied. Neither a growth mode nor a summable positive-weight resolvent on inverse integer paths proves that all positive integers belong to the root's reverse tree.

## Integer comparisons

```js
if(3n**41n>=2n**65n)throw Error("log bound");
if(100n**10795n*75863n**4223n>=2n**4100n*69n**10795n*100000n**4223n)throw Error("103/100 threshold");
if((3n*75863n)**4n*2n**5n*100n**4n>=3n**5n*100000n**4n*138n**4n)throw Error("tilted separation");
```

The last test is just the t=4/5 rational inequality expanded. The [finite Haar gap and min-entropy limit](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad) and the [physical normalized-carry archive](https://github.com/eliottcassidy2000/math/commit/3844263126c50542a1b0a797536f76738cc8e80b) are complementary: stationary peak-cylinder pressure is not the same as an inverse-tree pressure based at a fixed positive integer.

**Concurrent refinements.** The independent [positive-height interpolation replay](https://github.com/eliottcassidy2000/each-problem/commit/4ae960a11f1d3da9e0e83f4ffeaff5716b3591b5) proves the concrete rational .646 tilt with growth w^(1/5); the interval statement above is its continuum analogue. The independently derived [root Dirichlet identity](https://github.com/eliottcassidy2000/each-problem/commit/62d75990eafe97f50ecefcdad6e65f515c1804d2) proves that pressure strictly below 1/3 at z=1/2 would force finite harmonic mass of all ancestors and hence disprove Collatz, and also improves the certified rational anchored cutoff to 1.032 log₂X. No equality or derivative of the actual root pressure is asserted here.
