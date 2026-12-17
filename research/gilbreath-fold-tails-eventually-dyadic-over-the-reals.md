# Arbitrary fixed Gilbreath fold tails eventually have dyadic period

The [mod-210 swap](https://github.com/eliottcassidy2000/math/blob/4e1d012d5e56b3802063722d100256f1a516f531/research/gilbreath-mod-210-wheel-unbounded-histogram-swap.md) uses two unexpectedly finite exact tail cycles. The reason dyadic periods are available is a property of the **integer fold itself**, not just the Pascal shadow. It holds even for real entries.

For a nonnegative tail x of length k, let D(x) be the cumulative absolute-difference list starting at zero, with the initial zero dropped. Thus y₁=x₁ and y_i=|x_i−y_(i−1)| for y=D(x). Then:

1. Every orbit of D is eventually periodic with period dividing 2^(k−1), including for nonnegative **real** tails.
2. For integer tails bounded by M, one may take a transient length at most M(2^(k−1)−1).
3. Once the prefix of length k−1 has settled to period L, use the actual L successive last-prefix values as a drive. The exact period of the full tail is L or 2L; it is 2L precisely if the induced last-coordinate block map lands on a genuine two-cycle rather than a fixed point.

This is a uniform deterministic statement for finite tails; it makes no prediction that a particular periodic orbit has wall 1 or that a synthetic tape is prime.

## One-dimensional mechanism

Every fold u↦|u−a|, 0≤a≤M, maps [0,M] into itself. A finite composition F is continuous, 1-Lipschitz, and affine of slope +1 or −1 on finitely many subintervals. Its iteration on [0,M] always enters a fixed point or a two-cycle in finite time, even over the reals.

Indeed F has a fixed point c by continuity. The distances of an orbit from c decrease, so every limit point belongs to the at most two-point set {c−r,c+r} at the limiting distance r. F maps the actual omega-limit set onto itself, so F² fixes every point of that set. The even subsequence has a limit point d there, and since F² is nonexpansive and fixes d, the entire even subsequence converges to d. On each side sufficiently near d, F² is affine of slope ±1 and fixes d by continuity. Distances from d are therefore preserved in that neighborhood. Convergence forces exact equality after finitely many steps. In the integer case finiteness supplies a stronger clock bound: at most M transient block iterations on M+1 possible states. Any cycle is an isometry of its finite set on the real line, hence has length at most two.

## Tail induction

The first coordinate is constant. Assume the shorter prefix eventually has period L. On the stroboscopic times spaced L apart, the next coordinate is governed by exactly a composition F of L folds with that periodic prefix as drive. Apply the one-dimensional mechanism. The remaining transient at this stage uses at most ML steps for integers; summing over prefix lengths with L dividing the relevant power of two gives the stated bound. For real tails no finite-time bound depending only on M and k can hold: at length two, x₁=ε and x₂=1 subtract ε repeatedly before reaching the small two-cycle.

A period detected on the literal integer tail is an exact certificate for an infinite run, whereas reducing mod two can erase the last coordinate's actual two-cycle. For example (1,3) and (1,1) have the same initial mod-two state; the first literal state needs two steps before entering its alternating pair, and the second is already there. A difference in the lengths of the transients is not a new period.

## Archive routes

- [Signed Gilbreath difference flag](https://github.com/eliottcassidy2000/math/blob/c218a5cefff83f0e483738b5d7c20084226123df/research/heraclitus_gilbreath_signed_difference_flag_sharp_period.md) obtains periods from prescribed comparison signs over finite rings. No sign tape is assumed here: the folds supply it endogenously.
- [Two Cartier markings](https://github.com/eliottcassidy2000/math/blob/c218a5cefff83f0e483738b5d7c20084226123df/05-knowledge/results/riemann_pascal_carry_two_cartier_markings_20261212.md) separate a normalized read from a marked literal carry. Here the literal prefix drive, not its binary image, is what defines the stroboscopic return.
- [Bounded-span tournament ribbons](https://github.com/eliottcassidy2000/math/blob/c218a5cefff83f0e483738b5d7c20084226123df/01-canon/theorems/THM-4880-ribbon-tournaments-bounded-span-back-arcs-give-a-finite-state-transfer-for-hamiltonian-paths-strong-connectivity-is-regular-the-span-2-series-has-a-rank-14-integer-representation-irreducible-on-nonempty-words-47-needs-span-3.md) give a finite transfer for named local updates. The fold result shows why a comparable return clock can exist even when the local values range over a continuum.
