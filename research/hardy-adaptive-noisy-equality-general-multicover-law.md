# Exact adaptive noisy equality test for any family of binary words

Let a finite family of binary words contain a distinguished known word w*. You may query any allowed coordinate repeatedly, even if the choice depends on previous replies. The task is to decide whether the hidden word equals w*, with up to f wrong replies and s flagged erasures. Assume there is at least one rival, each differing at some allowed coordinate. If there are no rivals, the answer is known without any query. For d>=1 let

    M(d) = min Σ_i c_i over nonnegative integer query multiplicities,
           subject to Σ_{i : w_i≠w*_i} c_i >= d for every rival w≠w*.

Then the exact worst-case numbers of queries are

    adaptive: M(f+1)+f+s,
    fixed:    M(2f+s+1).

This contains the [dyadic wall parity-triple theorem](https://github.com/eliottcassidy2000/math/blob/366e4297a8f3ac8ffe21beac8a6a07f713f3ef55/research/hardy-gilbreath-dyadic-wall-adaptive-all-comparison-faults.md) and applies unchanged to the nondyadic wall where the comparison phases do not split into triples. No linearity is needed; equality to one declared word is essential. It does not reconstruct an unknown word or make any claim about faults in the underlying physical cells.

## Deficits and the matching adversary

Normalize replies at each coordinate by XOR with the corresponding known bit of w*. Let P be the number of nonzero normalized reports. A rival w has deficit max(0,f+1−D_w), with D_w its number of disagreements with all nonerased replies so far. If P>f, the reference is impossible. If all deficits vanish, every rival is impossible. Otherwise both a reference and some rival remain consistent with the fault bounds. Let B be the least number of additional *zero* replies, with freely chosen query coordinates, that covers all remaining deficits. This is the same integer multicover problem with nonuniform demands. Initially B=M(f+1).

A zero reply decreases deficits for rivals differing from the reference at that coordinate; a one reply decreases exactly the complementary rivals' deficits. Neither can increase any deficit. Choose a coordinate from an optimal remaining zero cover, guaranteeing that a zero drops B by one. A one cannot increase B and reduces f−P by one. The potential B+f−P therefore decreases by at least one on every unflagged reply that continues play. Erasures add at most s.

For the lower bound erase the first s queries and then answer zero until B=1. A zero reply cannot reduce B by more than one (otherwise append that query to the shorter residual cover to contradict minimality). Thus this takes at least M(f+1)−1 informative queries. At B=1 the outstanding set is nonempty and all its deficits are one. For each next query, answer zero if some outstanding rival remains, and otherwise answer one. The latter response leaves *all* the outstanding rivals because its coverage is complementary. This preserves B=1 for f replies without using more than the allowed f ones. Both hypotheses still fit, so another query is necessary.

For a fixed bank, two radius-f Hamming balls after up to s erasures are disjoint exactly when the reference-to-rival distance is at least 2f+s+1, which gives M and completes the comparison.

For the [synthetic wall comparison code](https://github.com/eliottcassidy2000/math/blob/7397d92fe6156a3d2364e639961e5b356899daa5/research/hadamard-gilbreath-binary-wall-optimal-return-comparisons.md), rivals are nonzero realizable comparison patterns and the reference is identically zero. The allowed coordinates are the reachable phases, with periodic repeats counted separately. This yields an exact optimization reduction for every recurrent phase pattern under those query rules; it does not require the actual prime-gap bulk to follow that code.
