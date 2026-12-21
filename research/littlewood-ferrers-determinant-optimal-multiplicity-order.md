# Optimal ordering of multiplicities for the Ferrers center read

Use the [many-height determinant theorem](weil-ferrers-flag-determinants-many-height-center-map.md): for descending cyclic heights with gaps g_i and multiset of positive multiplicities m_1,…,m_k, the central image at cut i of an ordering π has p-exponent
```
d_i(π)=max(0,g_i−1−v_p(m_{π(1)}+⋯+m_{π(i)})).
```
The whole image is cyclic and its exponent is the maximum of these cut exponents. Optimizing the ordering does **not** require sorting or testing k! permutations.

For i<k put h_i=gcd(i m_1,m_2−m_1,…,m_k−m_1); put h_k=Σ_j m_j. Then
```
max_π log_p |image(Z→Q_ab)| = max_i (g_i−1−v_p(h_i))_+.
```
Moreover the image order is at least p^d for *some* ordering iff one of these cut values is at least d. The center is erased by **every** ordering precisely when p^(g_i−1) divides h_i at all cuts.

## Proof and constructive witness

For i<k the gcd of all i-term subset sums divides each difference m_j−m_1: choose a common (i−1)-subset disjoint from both named indices, which exists since i≤k−1, and subtract the two sums. It then divides i m_1 by subtracting those differences from any one subset sum. Conversely h_i divides every such sum. The minimum p-valuation of i-term sums is therefore v_p(h_i). Any selected subset can be placed above the named cut, and the two maxima (over ordering and cut) commute; simultaneous optimization of all cuts is not needed. At the last cut the total is fixed. The same gcd argument gives a linear-size witness search at the winning cut. Test any one prefix set and, if necessary, the two sets realizing an exchange difference of minimum valuation. If the baseline prefix has larger valuation than h_i, then some exchange difference has exactly v_p(h_i); at least one of its two sets attains that valuation.

A useful expanded version is v_p(h_i)=min(v_p(i)+v_p(m_1), min_j v_p(m_j−m_1)) for i<k, with v_p(0)=∞. Thus a large individual multiplicity need not be decisive: if the inputs are mutually equal modulo p^b, the *cut index* itself can force extra erasure. For example, at p=5, six multiplicities all congruent to 1 mod 25 (not necessarily equal) give v_5(h_5)=1: a width-three gap at cut five can retain at most one digit under every ordering, whereas a width-three gap at cut four can retain two. If one multiplicity changes residue mod 5, the cut-five obstruction disappears. This is a statement about the determinant image of the marked affine piece, not its next full Aut or the existence of an ordering that erases a prescribed collection of different cuts.