# The first joint veto beyond the depth-118 singleton append bank

The [sharp short-append losses and parity alias](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md) enumerate the 24 positive singleton-bank sites through +144. Why is selecting subsets of those sites enough, given the larger multi-residue register? The exact answer extends well past +144.

For this old tape, and for batch size at most six, **every subset of singleton-admissible sites through +445 is fully admissible**. The first counterexample is at +446, prime 47, and takes four marks. For batches of size two the singleton rule first fails at +512 (prime 37); for batches of size three it first fails at +474 (prime 41).

## Exact saturation threshold calculation

Let B(W) be all integer offsets 1..W individually admitted by the singleton missing residues. For a nonsingleton active prime p and each missing residue m let w_p(m) be the first individually admissible offset attaining m. In the full batch regime the first failure due to p occurs at precisely max_m w_p(m), and requires at least |M_p| new marks. Necessity follows from one mark per named residue. Sufficiency chooses the first representative of each residue; these marks are distinct. Thus checking the union of all positions gives a certificate for every subset without doing any subset searches.

Using the [exact depth-118 register](./gilbreath-launch-minimal-missing-residue-register.md) and the [six-mark frontier](./weil-gilbreath-depth118-append-density-span-frontier.md), the full table for nonsingletons relevant to at most six marks is:

| Prime | Missing residues in order | First singleton-admissible offsets | Activation |
|---:|---|---|---:|
| 37 | 1,9 | 60,512 | 512 |
| 41 | 5,6,38 | 474,270,56 | 474 |
| 43 | 2,7,13,27,38 | 474,6,270,26,596 | 596 |
| 47 | 14,30,40,41 | 90,200,116,446 | 446 |

At +446 there are 69 individually admissible sites. The four missing 47-cells have respective available sets {90,372}, {200,294}, {116,210}, {446}. None of the other 62 sites helps fill these cells. Hence the exact generating polynomial of newly vetoed subsets at this first frontier, through order six, is the corresponding truncation of

    z^4 (2+z)^3 (1+z)^62.

The numbers are 8, 508, 15,878 for four, five, six marks. Below the frontier the extrema and parity aliases from +144 remain genuine for the entire sieve, not just singleton candidates. This is a statement of congruential admissibility, not prime realization or an integer driver bound above the original aperture.

The sharp frontier calculation uses the [common physical slot card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), the [cyclotomic trace gate](./exponential-integral-platonic-pole-stabilizer-ranks.md) as a separate example of local arms versus simultaneous coverage, and the [exact integer suffix comparison](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md) to distinguish this finite-state arithmetic test from a full integer fold.
