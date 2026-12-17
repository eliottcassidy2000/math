# The odd single-seam one-edit reset works at every odd period

[Gauss's finite calculation](https://github.com/eliottcassidy2000/math/blob/136d35470f13c50ea4bc14c3cee3a26e5dfee898/research/gauss-gilbreath-odd-seam-one-edit-reset.md) proposes one word that tolerates a substitution or deletion for the greedy matcher of the target w=(01)^k0, m=2k+1. Here is an all-order proof for k≥3. This is an upper bound; the all-order lower bound and uniqueness of the optimum are not claimed.

In a target phase i, a matching input advances i by one mod m and any other letter leaves i fixed. Write B=10, Z=0, C=BZ=100, A=B^k Z, and D=C B^(k−1) Z. The proposed input is
```
U = 00 A D^(k−2) C A.
```
These notations give exactly Gauss's proposed word: D=100(10)^(k−2)100. The literal word has length 2k²+2k+3=(m²+5)/2, matching the proposed examples 27, 43 and 63. The prose formula (m²+7)/2 in the earlier note is one too high.

## A coordinate that makes the B steps literal rotations

Put O_i=2i+1 (0≤i≤k−1), E_i=2i (0≤i≤k). The action of B on the set {E_0,O_0,...,O_(k−1)} is its cyclic successor, with coordinates 0,1,...,k in that order. B maps every other even state into that cycle: E_i goes to O_i for 1≤i<k, and E_k goes to E_0. Z fixes each odd state and sends E_i to O_i for i<k, or to E_0 for i=k. Consequently C maps O_i to O_(i+1 mod k) and E_i to O_i for i<k or O_0 for i=k.

After the prefix 00A, the unedited state image is O_0,...,O_(k−2). Indeed 00 takes the full set to all odds, B^k rotates it one position backwards in the extended cycle, and Z takes E_0 to O_0. Every once-edited version of 00A avoids state 2k: if the last letter is clean it is zero, and zero cannot produce 2k; if it is deleted, the preceding zero is still present. If it is flipped, the previous phase image is the clean image of 00B^k, which omits O_(k−1), the only phase from which that 1 can produce 2k.

## One block reduces the clean and contaminated bounds together

For 2≤r≤k−1 suppose the clean state lies in O_0,...,O_(r−1) and the once-edited state lies in [0,2r] ∪ {O_(k−1)}, where intervals denote actual phase labels. After one D block, the corresponding ranges are O_0,...,O_(r−2) and [0,2r−2] ∪ {O_(k−1)}.

For an unedited D, its first C sends O_i to O_(i+1) unless i=k−1. The B^(k−1) part then moves back two positions on the extended cycle of size k+1, and the final Z maps E_0 to O_0. This gives the clean bound. For a previously damaged input, apply the same calculation to even starts, using C(E_i)=O_i, and to O_(k−1), using C(O_(k−1))=O_0. They all land in the claimed contaminated range.

It remains to put an edit inside D when the incoming phase is a clean O_i, i≤r−1≤k−2.

1. If the edit is in C, its output is one of O_i, O_(i+1), E_(i+2), by applying the remaining two letters of 100 after the edit. On O_i the remaining B^(k−1) Z gives O_(i−2) for i≥2, O_0 at i=1, and O_(k−1) at i=0. On O_(i+1) or E_(i+2) it gives O_(i−1) for i≥1 and O_0 at i=0 (for the even state use one B first, including E_k→E_0). All lie in the desired contaminated range.
2. If the edit is in one of the central B's, that block becomes 0, 1, 00, or 11. On the extended cycle, 0 or 00 either stalls or makes the same single advance as B. Input 1 or 11 stalls at E_0; from an odd O_j it reaches E_(j+1) instead of the next cycle state. The next clean B sends that even state to exactly the successor that the unedited block would already have produced, so this is one lost cycle advance. If there is no further B, the final Z sends that even state to the same output that a clean B followed by Z would have produced. Thus the final cycle position (before applying Z when applicable) is the clean position or its predecessor, and the only wraparound alternative is O_(k−1). This proves the desired range.
3. If the edit is in the final Z, the preceding clean cycle position is E_0 at i=0 or O_(i−1) at i≥1. Deletion leaves that position; substituting a 1 can only give E_i. The label is at most 2r−2.

Starting with r=k−1 and applying k−2 blocks leaves clean phase O_0 and contaminated range {0,1,2,2k−1}. The final C sends this range into {O_0,O_1}, and A sends both to O_0. If the single edit instead occurs in the final C A, its incoming clean image is already a singleton; any edited suffix still maps that singleton to a singleton. This proves robustness for every odd m≥7, with no assertion that the final phase must be the same across different edited inputs.

This construction concerns the phase machine of a prescribed binary word. It does not assert the needed input word occurs among consecutive primes or reset an integer carry. The remaining question is a matching lower bound for all m.
