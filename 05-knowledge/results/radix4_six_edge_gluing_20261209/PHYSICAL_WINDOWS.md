# A physical four-choice Hamilton window on the 4^k scale

This gives an actual tournament count construction, beyond the Boolean address code. It grows the seam itself from [the pinned two-run method](../chan_pak_second_gap_interaction_lift_20261209/RECURSION_AND_ARITHMETIC.md); the four settings have **identical external comparisons at the growing block**.

Let B be a transitive block of L≥1 vertices. In all four settings exactly one exterior vertex, 2, beats all of B, and B beats the four other exterior vertices 3,4,5,6. Their default order is 2<3<4<5<6 with all comparisons forward. Change the following sets of exterior comparisons, and change no block contact:

| digit d | reverse exterior pairs | one-run skeletons | two-run skeletons |
|---:|---|---:|---:|
| −1 | 24,25 | 11 | 6 |
| 1 | 24,25,35 | 13 | 6 |
| 3 | 24,46 | 15 | 6 |
| 5 | 24,36 | 17 | 6 |

The labels in a pair designate the vertex names, not a path length. Only vertex 2 can enter a block run. Since it cannot occur twice in a Hamilton path, the block appears in at most two runs. A path with two runs must start in the block: otherwise 2 would have been used before the first run. Compressing the runs gives the pattern B,P,2,B,Q, where P is nonempty, P and Q partition the other four exterior vertices, and their named orders give the necessary directed paths. This is a tiny seam count: for the four settings above the two-run skeleton counts split by |P|=1,2,3,4 respectively as (2,3,1,0), (2,2,2,0), (1,2,2,1), (3,1,1,1). The total is six in each case despite the changed distribution. For one run, compress it to the unique block symbol; test the five labeled exterior vertices plus that symbol to obtain the table's first count. The replay enumerates only these seam words, independently of L.

One run uses the block in its unique ascending order. Two runs allow exactly 2^L−2 nonempty proper subsets for the first, with complementary second run; each has its internal order fixed. Therefore
\[
 H_d(L)=(12+d)+6(2^L-2)=6\cdot2^L+d .
\]
For L=2+2k this is \(24\cdot4^k+d\). Hence we get four consecutive odd totals at every power-of-four scale, beginning (23,25,27,29), then (95,97,99,101). Every digit residue modulo 8 occurs exactly once: the target chooses the reader, and the full set of contacts of the growing block remains fixed. Increasing scale physically means adjoining two more clone-chain vertices, one to each of two consecutive marked portions if desired. The portions merge into one transitive block with a unique return gate; the mixed dependence on their lengths is therefore forced, not an empirical cancellation of two independent slopes.

This gives an exact selector on the displayed windows and also the intermediate dyadic windows by allowing all L≥2. It is **not** a dense coverage claim: the centers remain the sparse set \(6\cdot2^L\). Changing the exterior reader can edit previously used exterior arcs; the construction does not yet store a sequence of past digits while retuning the seam. The next proof requirement is to make the six two-run skeletons a controllable supply instead of a constant, while preserving the four consecutive one-run readings. That is a concrete target for bringing more centers into the bank.
