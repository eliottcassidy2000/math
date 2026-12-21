# Short-word histograms do not price a Gilbreath apex

Extend [the synthetic inner-product tape](https://github.com/eliottcassidy2000/math/blob/18144a3df1122969c6bed271c494d94cfd7584df/research/erdos-gilbreath-one-bit-apex-inner-product-budget.md). For each n,k≥1 there is a family of positive integer half-gap tapes of length O(nk) with public parity, width-two bands, fixed endpoints, and **the same exact histogram of every contiguous word of length at most k**. More generally, the histogram of length ℓ on row r is public whenever ℓ+r≤k. On the same promise the apex is twice the inner product of n private bits on each of two interleaved shores. Thus exact deterministic communication with Bob reporting requires n bits, and the previous public-coin bounds still apply.

## Construction and the Lucas read

Use zero-based positions and the alternating background 3,2,3,2,... . Choose an even s≥k+2 and a power of two B≥4s. Choose t=2^d−1≥n+1 and length L=Bt+2. For j=1,...,n, write Alice's bit u_j and Bob's bit v_j into the four editable pairs starting at Bj+a s, a=0,1,2,3. The pair is

    (3 − 2(u_j XOR (a mod 2)), 2 + 2(v_j XOR floor(a/2))).

All other entries are public. Sites at even indexes belong to Alice and sites at odd indexes to Bob. The first difference row has value 1 everywhere except at an editable pair start, where it has value 1+2(u_j XOR (a mod 2))(v_j XOR floor(a/2)). This follows because the two neighboring entries are unchanged and have values 2 and 3 respectively. Subtract 1 and divide by 2: the first difference row becomes a binary word and subsequent actual rows are twice its XOR folds. In the final fold, the coefficient mask is (1+X)^(L−2)=(1+X^B)^t over F₂. Since t is all ones in binary, the mask has a 1 at every multiple of B through Bt and nowhere else. Exactly one of the four editable starts per j is a multiple of B, namely a=0. The apex is therefore 2 times the binary inner product. The all-ones exponent is needed only on the coarse lattice, not the entire tape.

## Why all short histograms are public

The four pairs in each private block are exactly the same multiset, independent of (u_j,v_j), and are surrounded by the same periodic background at the same parity. Any window of length at most k meets at most one editable pair. The start and finish margins mean every editable pair has the full set of possible relative placements within a window. Thus its entire contribution to each word histogram depends only on its two values and the public window length. Windows meeting no editable pair are fixed.

The multiset of even-indexed values and of odd-indexed values is fixed separately, so both shore totals are fixed. This supplies common endpoint positions (after summing the actual even gaps, twice the half-gap values). Each entry remains in a public band of width at most two and keeps its parity. The nonlocal result persists even if a protocol receives every stated histogram for free. For the general row claim, a length-ℓ window at absolute-difference depth r is a fixed function of the length-(ℓ+r) raw contiguous window at the same start. Pushing forward its known histogram proves the assertion, with no boundary discrepancy because the counts of these starting positions agree exactly.

For exact communication, the sign matrix of the answer bit on these locally encoded inputs is the rank-2^n Walsh matrix. A c-bit Bob-output protocol expresses it as a sum of at most 2^c rank-one signed rectangle matrices. Sending the n input bits attains the lower bound. The public-coin bounds are unchanged because this is an exact local encoding and the published upper and lower bounds for inner product apply. This is a statement about synthetically constructed tapes, not consecutive primes.

With the smallest allowed s,B,t the tape length is O(nk). A literal replay for n=1,2,3, k=1,...,6 and every input pair checked 504 tapes, all histograms and the full integer apex. The checks use only the displayed tape formula and adjacent absolute differences.
