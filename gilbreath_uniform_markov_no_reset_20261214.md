# A uniformly distributed, exponentially mixing driver can preserve half the bank forever

[One-step fold mixing from a full driver bank](https://github.com/eliottcassidy2000/math/commit/848ebe3ba058ebc02f60665f14a18c14fe5a7596) and [Shannon's uneven-support limit](https://github.com/eliottcassidy2000/math/commit/cd6c103320d6ba56d0251167a6b6056718adb0a1) assume fresh draws. Here even a stationary irreducible aperiodic finite Markov chain with **exactly uniform** driver marginals need not reset. The counterexample has the largest possible permanently protected integer width for a bank that visits every site. This makes the missing order information concrete; it is not a model for primes.

## Sharp recurrent width with all driver labels present

For cap C put W=ceil(C/2), and use folds F_e(x)=|x−e| with 0≤e≤C. If an interval of integer width w is to keep its width after a fold, the driver cannot be strictly inside it. When w>W, the integer e=C−w+1 lies strictly inside every possible interval of width w in [0,C]. Thus no protected width greater than W is possible along a tape that visits every driver.

The elementary return pair is

    (W+j, j),      1≤j≤C−W.

On [0,W] its first fold reflects the whole interval onto [j,W+j]; its second translates it back. Their composite is exactly x↦W−x. Use all those pairs, along with the singleton 0. If C is odd also use the singleton W, which just reflects the starting interval. These blocks contain every driver label exactly once. Concatenate in any order. The core [0,W] survives every block; at an intermediate phase it is just shifted by j. A periodic word with a uniformly random starting phase is one example with exactly uniform driver marginals.

## Aperiodic probabilistic version with an exact mixing time

At every block boundary choose each of the m=C−W return pairs and the s singleton blocks equiprobably and independently, where s=1 for even C and 2 for odd C. This is actually Markov on the driver labels: a first letter W+j goes deterministically to its partner j; every other letter chooses a fresh block start. It is irreducible, and the 0-loop makes it aperiodic. All columns of its transition matrix sum to one, so its stationary marginal is exactly uniform. Its stationary empirical histogram is uniform too. No tape supported on these blocks shrinks the protected interval. Starting at a second letter j is harmless: the initial full bank contains [j,W+j], and j sends it to [0,W]. In particular when W≥3, neither original parity rail of the full bank can reset.

Let q=m/(m+s). Lump labels into first letters, second letters, and singletons. The lumped transition goes from first to second deterministically, and otherwise goes to first with probability q and to a singleton with probability 1−q. If a_t is the probability of a first letter then a_(t+1)=q(1−a_t). By time two, conditional distributions within each class are uniform. At step t≥2 the deviations of the three class masses from stationarity are (−q,1,−(1−q)) times the first-class deviation at step t−1. Hence the exact worst-start total variation distance is

    (m+s)/(2m+s) · (m/(m+s))^(t−1),     t≥2.

It is exponentially mixing at each cap but takes order C to mix uniformly across caps, with zero chance of ever shrinking the protected width. The [replay](https://github.com/eliottcassidy2000/math/commit/e98dbdc89630b0d9d2bf91098d6be4b3d70d3d0a) tests the width and the total variation identity in 90,288 cap/start/time cases.

## At the sharp odd cap the dependence is forced

Let C=2W−1. In *any jointly stationary* uniform-driver process preserving an interval of width W, its lower endpoint L lies in [0,W−1]. A positive low label j<W subtracts j; a high label W+j reflects to j−L, with j=0 allowed. The mean of the signed j-terms cancels by uniformity, so stationarity gives E[L·1_(high)]=0. Every high label must therefore act at L=0. A positive high label starts an excursion L>0. A positive low label is the only kind that can end it; the two types have equal stationary frequencies. Balance of the indicator L>0 now gives that *every* positive low label ends an excursion. It must equal the preceding positive high label minus W. Thus after dropping the two idle labels 0,W, the order is forced into matched high-low pairs.

For the driver observable J taking +1 on positive high labels, −1 on positive low labels, and 0 on the two idle labels, E J=0. Unless an idle label occurs among times 0,…,t, J alternates. The union bound gives

    (−1)^t E[J(E_0)J(E_t)] ≥ 1−2(t+1)/W.

Thus long-range dependence on the scale C is intrinsic to a stationary full-alphabet process at the sharp odd protected width. What fails is not support overlap or the histogram, but the fresh choice of order after conditioning on the current interval.

**Archive transfers.** The [lattice parallelotope boundary result](https://github.com/eliottcassidy2000/math/commit/69361b40e18ce796cfdfa4415152372544bcff95) separates interior taps from boundary taps, motivating the strict-interior shrink test. The [reflected tournament grid experiments](https://github.com/eliottcassidy2000/math/commit/6438efc9c9c44982bd97ab3d965913acc2be716e) distinguish two operations whose ordered composite preserves a quantity; here the pair's composition is explicitly x↦W−x. The [Catalan opposite-class compression](https://github.com/eliottcassidy2000/math/commit/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646) suggests pairing marked types only after retaining the signed count; here stationarity of the excursion indicator forces the pairing at the sharp cap.
