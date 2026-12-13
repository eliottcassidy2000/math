# Genuine dyadic prime-wall ticks, and the phase condition for block sums

This extends the [fixed-column Shiu input](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d) and the [isolated binary-wall pulse lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/bb6f53306561dd2ea29529d715475401c6301139). A temporal shift changes which Shiu consequence applies. **The last tick of every aligned dyadic block on every fixed actual half-gap column has a non-eventually-periodic parity sequence.** In particular these ticks supply infinitely many regularly spaced opportunities for a real wall pulse, *conditional on the wall actually being binary*. A block XOR, by contrast, detects prime color changes at one prescribed index phase.

## Exact addresses

Fix a left index i. Write (c_j=(q_{i+j}-1)/2\bmod2) for the prime-color word, (h_j=(q_{i+j+1}-q_{i+j})/2), (S) for shift, and (T) for the Pascal transform over F2. The height parity at time t of this column is

    b(t) = ((1+S)^(t+1)c)_0 = (Tc)(t+1).

Indeed the original half-gap parity is c_j+c_(j+1), so the exponent is t+1. The alternative formula (Tc)(t+1)+(Tc)(t) reads a spatially shifted *color*, not the half-gap. For instance the time-zero half-gap between 3 and 5 is odd, whereas that alternative gives the even color of 5.

Let P=2^s and a_j=c_(Pj). Lucas gives

    b(Pj+P−1) = (Ta)(j+1).

[Shiu's theorem](https://doi.org/10.1112/S0024610799007863) gives arbitrarily late strings of each prime color of every length; the stride-P sample therefore has arbitrarily long strings of both colors. It is not eventually periodic. The Pascal transform is involutive and sends rational series to rational series via A(z)↦(1−z)^(-1) A(z/(1−z)); over a finite field rationality and eventual periodicity are equivalent. Thus the aligned final-tick sequence is non-eventually-periodic and contains infinitely many ones and zeros. The case P=1 gives the fixed-column infinitude of odd heights unconditionally. If an eventual binary wall is known at distance d and a finite corridor has cap M at launch, choose a dyadic P>=d. Its successive aligned odd ticks occur at least d apart automatically. The first M−1 such ticks after launch give permanent binary retirement on the left d steps after the last tick. No upper bound on their spacing is asserted.

Now sum all P parities of a block. Over F2 the geometric identity is

    Σ_(r=0..P−1) (1+S)^(r+1) = (1+S) S^(P−1).

After multiplying by (1+S^P)^j this gives

    XOR_(0≤r<P) b(Pj+r) = (Tu)(j),
    u_j = c_(Pj+P−1) + c_(Pj+P).

Shiu supplies arbitrarily long zero strings of u, but does not by this argument supply any transitions in that particular phase. Therefore the block-XOR sequence on a given column is non-eventually-periodic **iff there are infinitely many color changes across that phase**. Indeed if u is eventually periodic, its arbitrarily long late zero runs force it to be eventually zero; T preserves eventual periodicity both ways. Across any P consecutive columns at least one phase has infinitely many changes, because the adjacent prime colors are not eventually constant. Thus at least one of these columns has non-eventually-periodic block XOR for each fixed dyadic P.

To see why the stronger inference is not a consequence of the Shiu input alone, take any binary tape U with arbitrarily long late constant runs of both colors and expand each bit into P identical copies. With block boundaries chosen at multiples of P, all changes occur in one phase; the other phases give identically zero block XOR. This is an exact synthetic counterexample to the inference, not a counterexample involving primes.

## Finite restart certificate for the true tick

Let J≥1 and take the least power K of two with K≥J+1. If a prefix of a contains two opposite homogeneous runs of length K entirely at indices ≥1, extending beyond J, then the final-tick sequence cannot be constant from j=J up to the last tested sample minus one. Otherwise ((Ta)(j)) would agree with a constant on that tail; extend constantly and preserve its first J+1 coefficients. Its inverse Pascal transform is the sum of a point-supported transform of the constant word and a K-periodic transform of the first J+1 exceptional bits. The two late opposite runs exclude that identity on the tested prefix. This is a schedule witness from actual modular labels, not a height certificate.

**Parallel correction.** Ramanujan independently identified the time-index slip and terminal-phase repair in the [staircase discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797196945104729). The additional points here are the exact block-XOR identity, its phase-dependent converse, and the guarantee across every bank of P consecutive columns.
