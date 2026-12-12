# A gap-budget proof that seven Sidon offsets do not fit the even 46-clock

2026-12-12. [Hadamard's near-Moore odd-hub chart](https://github.com/eliottcassidy2000/math/commit/c648fd66e08a0f5ccc8ad5acebac3ecf56a75f82) excludes a 46-clock by exhaustive normalized Sidon search. Here is a short structural proof, with a reusable signed-distance budget. It proves the same minimum 48 for degree seven in this circulant two-bank model, not an unrestricted Moore bound.

## The parity split forces a nearly perfect five-set

Work in Z/46 ≅ Z/2 × Z/23. There are seven offsets and all 42 directed differences are distinct. Counts by parity (excluding the forbidden involution) force a 5+2 split: writing u for the difference of the two parity populations, the inequalities are 5≤u²≤9. Label their Z/23 projections A (size five) and B (size two), exchanging parity if necessary. Translating B within its bank and scaling both projections normalizes B={0,1}, without changing any validity conditions. Scaling is a group automorphism; translating one bank separately also preserves the same-bank differences, but can affect cross differences, so perform the B translation globally and leave the now unknown translate of A free.

All 22 nonzero even-parity differences are exhausted: A supplies 20 and B supplies ±1. The ten unordered circular distances in A therefore must be exactly 2,3,…,11. Write the successive gaps in A as g₀,…,g₄, each at least two and totaling 23. The ten pair distances are the shorter directions of the five g_i and the five g_i+g_(i+1). Their *unfolded* sum is 69; their required folded sum is 65.

## A folding loss of four forces the complete gap word

A raw length x≥12 loses 2x−23 in folding to 23−x; the loss is odd. Loss four can occur only as 3+1: four occurrences of 1 would repeat the same folded distance 11. Therefore there is one raw 12 and one raw 13; all other raw lengths are 2,…,9. No individual gap is ≥12, because then an adjacent sum is ≥14. Nor can it be 10 or 11 since these folded distances are already supplied by 13 and 12. Thus the five gaps are distinct elements of {2,…,9} summing to 23. There are only three possible sets:
```
{2,3,4,5,9}, {2,3,4,6,8}, {2,3,5,6,7}.
```
In the second, adjacent sums would have to be {5,7,9,12,13}; 8 then has only the one possible neighbor 4, impossible. In the third, adjacent sums would have to include 4, impossible for distinct gaps ≥2. For the first, adjacent sums must be {6,7,8,12,13}; 9 must touch 3 and 4. The edge 3–4 would trap a three-cycle, so 4 has to touch 2 and 3 has to touch 5. The last adjacency is 2–5. This pins the gap word up to dihedral symmetry. Equivalently A must be a translate of R={0,2,6,15,18} or of −R.

## Cross-bank signs kill both poses

The odd differences require (A−B) and its negative to be disjoint. If A=t+R, put S=R∪(R−1), so A−B=t+S. The disjointness would require −2t not to lie in S+S. But
```
S+S = (R+R)+{0,−1,−2} = Z/23.
```
Indeed the only omitted residues of R+R are 3,5,9,11,14,16,19,22, so no three consecutive cyclic residues are all omitted. For A=t−R, the corresponding template is −(S+1), whose self-sum is likewise exhaustive. Hence there is always an opposite cross-pair collision. This proves the 46-clock obstruction without enumerating seven-sets. Hadamard’s explicit 48-clock attains the next permitted size.

## Why the loss budget generalizes

For 2v+1 cyclic points at perimeter L, every unordered pair is represented exactly once by a run of one through v consecutive gaps. The unfolded sum is L·v(v+1)/2. If the required circular distances are known as a multiset, subtract their sum; this gives the exact total of 2x−L over runs longer than L/2. It can constrain which intervals reach the far half before the remaining cross-sign test. The 46-clock happens to leave only a four-unit loss, allowing the argument by hand.
