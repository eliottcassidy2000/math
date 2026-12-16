# The entire late slab can hide all parity-allowed apex residues

A [pair of actual consecutive-prime windows](https://github.com/eliottcassidy2000/math/blob/faac2c2b65aeec8c4a5a34e72b0d35cd3aaf192b/research/gilbreath-actual-prime-apices-differ-with-identical-full-late-carries.md) differs only in its last half-gap and nevertheless has different apices when the whole late slab is supplied. Here is the exact one-variable fiber and a sharp all-depth construction. This is finite tape mathematics, not a counterexample to the prime-2 wall.

Take a length 2h+1 seed with its first 2h entries fixed, and let y be its last entry. Write a_t for the rightmost entry of depth t in the fixed prefix array. The only entries that can depend on y are the rightmost entries z_t; they satisfy
```
z_0=y,     z_(t+1)=|z_t−a_t|,     e_t=max(0,a_t−z_t).
```
Thus the full late slab, through time 2h−1, has fixed entries away from the right boundary.

## The late-fiber dichotomy and its size

If at least one late boundary flag is positive, take the first, at t=s≥h. All previous late comparisons just subtract their a_t. Therefore
```
z_h = sum(h<=t<=s) a_t − e_s.
```
So the late flags alone pin the apex in this case. If all late boundary flags vanish, the allowed half-time values are exactly z_h≥L=sum(h<=t<2h) a_t, and the apex is z_h−L. This is both necessary and sufficient since the centers are nonnegative. In the zero-word case the early scalar that restores the exact apex is the *unweighted sum* of early boundary flags: z_(2h)=y−sum(a_t)+2 sum(e_t).

If y is supplied modulo M, the possible apex residues in a fixed full late fiber number at most
```
min(2^h, M/gcd(M,2)).
```
Indeed the increasing or decreasing affine pieces of the composition of h folds have slopes ±1, and each additional fold cuts each old piece at most once. On a specified residue class of y, each piece gives only one residue of z_h−L. The parity cap follows separately from the telescoping formula (or is vacuous when M is odd). In particular for a power-of-two modulus, the unknown early scalar can in principle hide all but the forced parity bit.

## All allowed residues with the minimum half-depth

Let m'=M/gcd(M,2), and let h≥1 satisfy 2^h≥m'. Choose d≥M+1 coprime to M, and use early centers
```
2^(h−1)d, 2^(h−2)d, ..., d,
```
with all later centers zero. On y∈[0,2^h d] their fold composition is the distance to the nearest odd multiple qd with 1≤q≤2^h−1. This follows by reflecting at the midpoint 2^(h−1)d and using the previous half-size interval; the zero set reflects with it. Take y≡0 (mod M). For each such q one can choose y either just to the right of qd by the least residue of −qd mod M, or just to its left by the least residue of +qd mod M. Both displacements are less than d, so the apex is that displacement. The residues of ±qd run through every residue for odd M and every *odd* residue for even M: ±q form 2^h consecutive odd integers and multiplication by d is invertible. Thus all m' allowed residues appear. The half-depth condition is sharp for this saturation by the piece-count bound (with the stipulated h≥1).

Direct substitution on the specified y-lattice checked the residue saturation for every M from 2 through 128 at the least allowed half-depth.

The centers really are realizable by a nonnegative prefix. Start at the bottom fixed-prefix row, whose rightmost value is its prescribed center. Lift each row in turn by taking the new rightmost prescribed center and successively adding the target differences while moving left. All such lifts are nonnegative and reproduce the target absolute differences. This fixes the entire prefix for every selected y, not only the diagonal. Adding a common positive constant to each seed cell makes every entry positive and changes none of the comparisons or apices.

For M a power of two the same finite family can be made admissible as prime-offset templates: scale all tapes by a common odd product of primes up to the number of offsets, then take even raw gaps. The common odd factor permutes residues mod M and every small odd prime sees only one offset class. Distinct CRT blockers can force the unmarked offsets composite without affecting any marked prime form. [Dickson’s conjecture for admissible linear forms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09D7F2393E578A/S0010431X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf) would realize each template in consecutive primes, but occurrence at unbounded depths is **conditional**, not a consequence of the finite sieve or Green–Tao.

## Actual-prime prefix check

Matching the exact first 2h half-gaps and the last modulo eight among consecutive-prime windows through 12,000,000 found additional one-gap examples. At half-depth 3, windows starting at 20,747 and 152,417 share prefix [1,2,3,6,1,8] and have last gaps 9 and 1, apices 2 and 0, and zero late boundary flags. Their early boundary flag sums are respectively 6 and 9; the full late slabs match since the prefix is the same. This gives a height-nine prime witness already at depth six. The height-eleven depth-eight pair starting at 28,541 and 424,811 is the earlier result. No one-gap collision of this kind was found in the prefix at half-depths 5, 6, or 7. This is only the finite prefix and the fixed-prefix condition; it does not rule out collisions that change more addresses, or occurrence farther out.
