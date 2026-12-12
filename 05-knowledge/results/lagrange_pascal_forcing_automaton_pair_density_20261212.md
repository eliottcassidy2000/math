# The Pascal forcing relation has a tiny counting automaton

**Proved.** Fix prime p and h≥2, with ℓ=h−1. For all (p,ℓ) except (2,1), arbitrary fixed-Pascal carrier cardinalities can be counted digitwise with only ℓ+2 live states and one rejecting state, independently of the magnitude of the rank. For independent uniform d-digit ranks J,U, the probability that J forces U modulo p^h converges exponentially to
$$
1-\frac{1-2p^{-2\ell}}{2[1-(2+1/p)p^{-2\ell}]} .
$$
Examples are 13/27 for p^h=8 and 19/40 for p^h=9. The exceptional mod-4 dyadic density is exactly binom(2d+1,d)/4^d, tending to 0 at order d^(−1/2). These are proportions among **ordered** pairs in the full digit box, rather than conditional on U≤J. This extends [Fermat’s arbitrary-rank borrow criterion](https://github.com/eliottcassidy2000/math/commit/01d206a53099907229e1de02183cbd1a7f2b387d) and complements the [prime-power carrier cardinality](https://github.com/eliottcassidy2000/math/commit/83c8c080d166802e2e8cd69ac2146b8ae165507d) and its [single-leading-digit extension](https://github.com/eliottcassidy2000/math/commit/528c281cd4923c97868f9cf62dfa22e742d92174). We count fixed Pascal supports, not freely weighted repairs.

## Only a single token needs to be remembered

Use Fermat’s recurrence scanning digits from high to low: the new surplus is the digit difference Δ plus (p−1) times the sum of the previous ℓ surpluses. A negative surplus rejects the pair. On a finite prefix, initial history is zero.

For p≥3, if the history sum reaches 2, the minimum next surplus is p−1≥2; this establishes a permanent all-suffix acceptance state. For p=2 and ℓ≥2, two distinct nonzero entries in the history guarantee the next entry is at least 1, and at least one of the old entries survives the shift. This invariant persists. A latest entry of at least 2 first ensures another positive entry beside it, then the same invariant applies. Thus for either model we only keep track of the empty history and the age a∈{0,…,ℓ−1} of a single 1, besides permanent acceptance.

At each fixed digit of J, run over all p choices for the digit of U. From empty, the new surplus is Δ. From age a it is Δ+p−1. A value ≥2 jumps to permanent acceptance; a zero just advances the age (expires if it is the oldest); a one resets the age to zero if the old entry expires or is absent, and otherwise jumps to permanent acceptance. All final nonrejecting states count. Multiply the permanent count by p at every remaining digit, and accumulate counts in the other states by those transitions. This costs O(d p ℓ) elementary integer updates for a given upper rank. It need not enumerate any individual lower rank.

## Uniform pairs and the limiting density

For independent uniform digits the differences satisfy Pr(Δ=r)=(p−|r|)/p². Put z=1/p². From a live single-1 state, making zero has probability z and making one has probability 2z; all other possibilities go to permanent acceptance. Let E be the eventual rejection probability from the empty state and B its value just after creating a single 1. With a single 1 there can be no rejection before it expires. The only ways to avoid acceptance up to that expiry are to make ℓ zeros (return to empty) or to make ℓ−1 zeros followed by a one (restart at age 0). Hence
$$
B=z^\ell E+2z^\ell B.
$$
From empty, a negative difference rejects immediately, a zero returns empty, a one creates the fresh token, and larger differences accept permanently. Thus
$$
E=\frac{p-1}{2p}+\frac{1}{p}E+\frac{p-1}{p^2}B.
$$
Solving gives the stated limit 1−E. From any transient state, at most ℓ+1 repetitions of the most negative difference bring certain rejection, with probability at least z^(ℓ+1). Absorption tails are therefore geometric in blocks of ℓ+1 digits, giving the claimed exponential convergence.

At p=2,ℓ=1 the recurrence is instead an uncapped random walk with increments −1,0,+1 of probabilities 1/4,1/2,1/4. Reflection at the first visit to −1 shows that for an endpoint s≥0 the surviving mass equals Pr(S_d=s)−Pr(S_d=s+2); paths reflected through −1 have the same weight, including their flat steps. Sum over s. Since S_d is distributed as Binomial(2d,1/2)−d, the survival probability is [binom(2d,d)+binom(2d,d+1)]/4^d, as claimed.

## Independent finite replay

On every ordered pair from digit boxes p^d≤140 for p=2,3,5,7 and ℓ≤5 (excluding the exceptional case), compare the compact transitions against direct evaluation of all integer surpluses in Fermat's recurrence. All 217,901 tests agreed.
