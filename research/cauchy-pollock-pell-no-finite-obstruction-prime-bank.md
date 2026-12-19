# No finite prime bank contains all odd-valuation obstructions on the 215 Pell branch

This starts from [Gauss's six-clock hidden-partner argument](https://github.com/eliottcassidy2000/math/commit/54ab8026e15b109bafcce17630fd5708d980ccb9) and the [eleven-clock extension](./cauchy-pollock-centered-pell-joint-eleven-prime-clocks.md). The new point is not a larger search over primes: for every finite set of primes there is a full arithmetic progression of Pell steps on which some prime **outside** that set has odd valuation and is 3 mod 4. In particular infinitely many distinct primes occur as such obstructions.

## Setup

Use [Hadamard's positive distinct FCC branch](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md):
`(k_t,L_t)^T=M^t(43,157)^T`, with M=[[241,66],[880,241]]. The paired Pythagorean read would require the positive integer N_t=(25k_t²+5)/6 to be a sum of two squares. Each k_t is odd. The numerator is 6 mod 8, hence N_t≡1 mod 4. Therefore an even number of primes 3 mod 4 divide N_t to odd valuation. This evenness statement is about each actual integer on the supplied Pell sequence.

The marked 23 phase gives arbitrary precision. For t=3j, k≡20 and L≡19 mod 23, and M³≡I+23U mod 23² with upper row of U equal to (0,11). Adding 23^u to j changes the next digit of k by the unit 11L mod 23, by binomial expansion. The derivative of 25k²+5 is also a unit at this first coordinate. It follows that for every e≥1 there is one class of j mod 23^(e−1) giving v_23(N_(3j))≥e, and among its 23 lifts precisely one gives valuation at least e+1. Thus arbitrary exact positive valuations occur, and each can be locked on a progression with step 3·23^e.

## Keep every other named valuation fixed while flipping 23

Enlarge the specified finite set to contain 23, and ignore primes not 3 mod 4. For each remaining prime p≠23 choose a period T_p of M modulo p; it exists because M is invertible over the finite field. Working mod p^a, a period dividing T_p p^(a−1) suffices by binomial expansion. Crucially increasing the precision of a p-adic test does not increase the 23-power of this period.

1. Choose A greater than all v_23(T_p), and choose one t_0 at exact 23-valuation A.
2. For each p≠23 in the named set let e_p=v_p(N_(t_0)). Force t≡t_0 mod T_p p^(e_p+1). This fixes v_p(N_t)=e_p; the extra digit in the exponent is enough even after dividing the numerator by 6 at p=3. Let K be the least common multiple of those periods. Then v_23(K)<A.
3. One progression satisfying the common base t≡t_0 mod K keeps 23-valuation A by taking t≡t_0 mod 3·23^A. For the other, lift the same class t_0 to hit valuation A+1 instead of A, then choose a non-root child at the next digit. This changes t only by a multiple of 3·23^(A−1), so the new class modulo 3·23^(A+1) is compatible with t≡t_0 mod K. CRT works for both progressions: their shared factors are at most one 3 and 23 to a power less than A.
4. The parity of the count of named primes of odd valuation differs on the two progressions. On the one where it is odd, the total count must still be even. Some prime outside the bank is therefore an obstruction at **every** step on that progression.

The outside prime can vary across the progression. For any fixed finite bank the progression has positive density among iteration indices, but these densities are not asserted to be uniform as the bank grows. Nor do we assert that the bank misses the *exclusion itself* there: by construction at least one already named obstruction is present. What can never be exhausted by a finite bank is the collection of individual odd-valuation obstruction primes.

## Explicit example for the eleven clocks

For the bank 7,23,67,107,127,163,347,443,547,683,743, the seed norm is 7705=5·23·67. Take

    K = lcm(3,17·67,53,63,41,173,221,137,341,31)
      = 16382810260029213,
    t ≡ 0 (mod K),        t ≡ 27 (mod 3·23²).

The small modular replay at t=27 gives v_23(N_t)=2 (the numerator mod 23³ is 4·23²). The restrictions at all other bank primes freeze the seed valuation, so **67 alone is odd in the named bank**. The CRT gives

    t = 5750366401270253763 + 8666506627555453677·j,   j≥0.

For every such t a prime 3 mod 4 outside the eleven is necessarily present at odd valuation. No enormous norm needs to be generated or divided to verify the progression; only the fixed small-prime periods and the residue at t=27 enter.

Archive ledger: the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) suggests preserving the entire known state while changing one marked query; [the October adaptive mod-19 certificates](../05-knowledge/results/adaptive_mod19_certificate_memory_20261004.md) separate a completed marked prefix from future digits; [July's unit-residue lemma](../01-canon/theorems/THM-593-unit-residue-lemma-tight-slope.md) is an example where removing one side forces a missing arithmetic witness; [the October composite Pell tree](../05-knowledge/results/tree_resonance_composite_pell_20261013b.md) tracks fixed levels separately from an unbounded arithmetic family. These are structural cross-checks. The result here concerns the sum-of-two-squares obstruction on one pinned chart, not either full Pollock conjecture.
