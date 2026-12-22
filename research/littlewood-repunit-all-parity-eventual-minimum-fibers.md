# Eventual minimum fibers in every radix/multiplicity/lane parity

A corollary of [unique even maxima](littlewood-alternating-repunit-even-autocorrelation-maximum.md), [odd-lane affine optimum](littlewood-repunit-odd-lane-eventual-maximizer.md), and [even-lane one-defect optimum](littlewood-repunit-even-lane-frustrated-odd-eventual-maximizer.md), together with the peer's exact leading spectral orbit for b≥3. This extends the independently observed odd-fold/even-radix unique minimum to every parity combination.

Let M=b^r+1, S=(b^r−1)/(b−1), b≥3. Define the set Q of signed offsets by
```
r odd:   Q = { ± M/(b+1) };
r even:  Q = { ± [(-1)^j M−2b^j]/(b+1) : j=0,...,r−1 }.
```
All these values are integers. For sufficiently large m within each parity class, the exact minimum fiber locations are as follows (residues modulo M):
```
b+m odd:    unique point (m S+M)/2.
b+m even:   all points (m S+M+q)/2, q∈Q.
```
Hence the number of eventual minima is one in opposite-parity cases, and 2 (r odd) or 2r (r even) in same-parity cases. The numerator parities in these formulas are always even.

## Proof

For the leading frequencies ±b^j, the centered phase variables
    z_j = [b^j t−m(S−2P_j)/2]/M mod1, P_j=(b^j−1)/(b−1),
obey z_(j+1)=b z_j+m/2 mod1, z_r=−z_0. The leading score is the sum of cos(2πz_j). Minimizing it is exactly maximizing the cosine sum in w_j=z_j+1/2 modulo one. Its new recurrence is
    w_(j+1)=b w_j+(m+1−b)/2 mod1, w_r=−w_0.
If b+m is odd this is the homogeneous recurrence. Maximum score r occurs only at w_0=...=w_(r−1)=0, whose unique lattice point is (mS+M)/2. If b+m is even, this is the affine runner with shift 1/2. The prior exact optimizations give w_0=q/(2M) for q∈Q. Solving for t gives (mS−M+q)/2, equivalent to the displayed formula modulo M.

In each case the indicated lattice points satisfy the correct original phase grid and all maximizing transformed phases have been classified. A strict gap in the leading score and smaller moduli for the remaining Fourier frequencies give eventual exclusion of every other residue. In the multiple-point cases the genuine affine digit-rotation symmetry t→b t+m and reflection act transitively on the minima (translation by half in the phase coordinates turns this action into the affine runner). Therefore the full convolution values, not merely their leading terms, are exactly tied on those positions. An effective sufficient onset follows from the same finite spectral margin inequality as in the maximum theorem.

The complementary maximum classification is:
- even m: unique center mS/2 at *every* order by autocorrelation;
- odd m: eventual Q-family at (mS+q)/2.
This makes both parity choices explicit. Binary radix b=2 instead has the exceptional-residue exact group algebra law for every m, since all nontrivial spectral moduli tie.

Archive joins: [C5 group algebra character bridge](https://github.com/eliottcassidy2000/math/commit/072cd911c3a6c36b9b040c9d142bb21b8baf1d55), [alternating-group parity spectral geometry](https://github.com/eliottcassidy2000/math/commit/8779608741dde02edb2be84f0c1067f01249455a), [phase-colored Pascal harmonic windows](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md). This is a full eventual extremum location theorem for the binomial fibers, not a pi approximation result.
