# An antipodal lift for dyadic absolute differences

[Weil's pair-repair lift](https://github.com/eliottcassidy2000/math/blob/9f7fec037a14581ae5badf364b91c1fab82ee965/research/weil-gilbreath-dyadic-pair-repair-and-bounded-lift.md) gives a positive lift bounded by 8Z+3 with all starting pairs unequal. The [endpoint-ratio wheel](https://github.com/eliottcassidy2000/math/blob/844d112c429d62e243798f58bc8c124a84cff64b/research/gilbreath-repeated-prime-blocks-endpoint-ratio-wheel.md) suggests keeping a moving endpoint as a state. An antipodal state improves the height to **2Z**, makes all internal starting differences *exactly* Z, and counts the lifts. This is an integer tape construction, not prime-gap realization.

## The circle identity

Let Z≥1 and let a_j be residues in {0,…,2Z−1}. The j-th pair of positive input entries is
```
(1+a_j, 1+b_j),   b_j = a_j+Z modulo 2Z.
```
Its internal difference is Z. Across the seam let m_j=|b_j−a_(j+1)|. The two second-row entries from this seam are both |m_j−Z|. Since b_j is antipodal to a_j on the circle of length 2Z,
```
||b_j−a_(j+1)|−Z| = min(|a_j−a_(j+1)|, 2Z−|a_j−a_(j+1)|).
```
Given any prescribed list z_j in [0,Z], choose a_(j+1)=a_j±z_j on the circle. Its two-fold image is the doubled list (z_0,z_0,z_1,z_1,…). With a free initial state this gives exactly 2Z·2^u antipodal lifts, where u counts targets strictly between 0 and Z; endpoints have a single signed step. This directly couples the successive seam labels rather than treating gaps as independent. For the zero list Z may be taken as 1.

This can be used recursively when reversing a binary pair clock: each inverse pair stage sends a list of length L to a list of length 2L+2 while multiplying its positive height cap by at most two. After d such stages the respective bounds are 2^d(L+2)−2 and 2^d max(1,Z). The statement concerns paired coarse rows, where each lifted tape projects to the previous list after the two folds and pair compression.

## When one color can be removed

If Z has an odd divisor d>1, start a in a nonzero class modulo d and keep that condition at every step. For any prescribed z the two candidates a±z cannot both be 0 mod d, since then 2a would vanish. So all odd-divisor cases admit a lift bounded by **2Z−1**: the deleted label 2Z would require one of a_j,b_j to be 2Z−1, which can be avoided by instead maintaining the forbidden class −1 mod d (translate the preceding argument). Both antipodes have the same residue mod d.

If Z is a power of two, the bound 2Z is **necessary in the fixed-internal-difference-Z class** for some finite target list. Under any smaller height cap, the admissible pair starts project modulo Z to a subset of the circle missing at least one residue. Rotate it so the omitted residue is 0. With internal difference Z the antipodal identity still applies, and a target z requires a transition by ±z modulo Z. For a 2-power subgroup H of that circle let W_H be a word on H that kills all possible starts within H when 0 is forbidden. For H={0}, use the empty word. If H' is the unique index-two subgroup and x belongs to H outside H', take W_H = W_(H'), x, W_(H'). After the first word the remaining candidates inside H belong to the other coset. The step ±x moves all of those into H', because +x and −x represent the same nonzero coset; the second word then kills them. Induction gives a word of length Z−1 killing the full circle. All its letters can be taken in [1,Z−1] for Z>1. The Z=1 case already needs two positive entries with internal difference 1. Thus, in this fixed-difference class, deleting one level is possible exactly when Z is not a power of two. No comparable necessity is asserted if the internal differences are allowed to vary.

Checks: the circle identity was replayed for every ordered pair of states with 1≤Z≤10. The coarse list (2,5,0,1,4,5,3), for example, has the input (1,6,3,8,8,3,8,3,9,4,3,8,8,3,1,6); every pair differs by five and its second row is precisely the doubled target. The construction explains a family of perfectly consistent integer seams, not which of them can be consecutive prime gaps.
