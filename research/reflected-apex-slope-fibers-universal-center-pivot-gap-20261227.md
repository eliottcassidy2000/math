# Exact reflected slope fibers and universal one-pivot gap menu for a strong apex

**Theorem.** For a fixed binary collar width r, the difference between a word and its bit reversal identifies *all* antisymmetric pair states: 00/11 is one state, 01 and 10 are separate states. The resulting 3^floor(r/2) slope fibers are exact. A fiber with z equal pairs has size 2^(z+[r odd]). Within any fixed pattern of equal and unequal pairs the symmetric and antisymmetric menus are additively independent for the actual weighted Hamilton count. Moreover, at an odd collar of width 2m+1 every even signed gap 2q, |q|≤2^(m−1), is realized by changing the **same central apex arc**, with all other arcs fixed within the pair of boards. This interval is sharp for that pivot. Both boards can be made strong at arbitrarily large outer scales, and the gap is unaffected by any choice of orientations of the unequal reflected pairs. This is universality of differences across selectable centers, NOT a proof of exact Chan–Pak coverage at a specified absolute count.

## 1. Exact slope identification

Number sites j=0,...,r−1 from the most significant end; m=floor(r/2). Write R for reversal of a word u, and d_j=b_j−b_(r−1−j)∈{−1,0,1} for j<m. Then
```
u−Ru = sum_j d_j w_j,     w_j=2^(r−1−j)−2^j.
```
The weights are strictly superincreasing: w_j>sum_(k>j)w_k, by summing the two geometric series (every high power exceeds the remaining high powers plus the available correction). Also v₂(w_j)=j. Suppose two distinct ternary arrays give the same sum and let j be the first discrepancy e_j∈{−2,−1,1,2}. If e_j is odd, reduction modulo 2^(j+1) contradicts equality. If e_j=±2, its term strictly dominates all later terms by superincrease. Thus there is no collision. The slope fixes d exactly, and every d=0 permits independently either 00 or 11; the possible center bit is free. In particular no different antisymmetric pattern can be used to change a microscopic correction without changing the slope.

The exact ordinary one-apex formula is H=1+F(w), where
```
F(w)=sum_(i<j) a_(j−i) b_i(1−b_j),
a_1=2, a_d=2^(d−1) for d≥2.
```
See the [independent Session 293 path-DP and weighted inversion replay](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/05-knowledge/results/session293_cycle_returns_20261113/audit/verify_opening_switches_independent.py) and [fixed carry-center identity](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/05-knowledge/results/chanpak_one_apex_exact_carry_center_difference_20261210.md).

## 2. Literal even/odd reflection decomposition

Write b=s+t with s=(b+Rb)/2 and t=(b−Rb)/2. The quadratic matrix of F has entries depending only on distance, so it commutes with R; therefore s^T K t=0. The linear part is separately additive as well. For each fixed choice of which pairs are equal, s and t range independently: equal pairs have s=0 or 1 and t=0; unequal pairs have s=1/2 and t=±1/2; the possible center belongs to s. Consequently F is exactly a sum of a function of s and a function of t (integer differences after choosing a baseline). This includes the [public interleaved two-menu cancellation](https://github.com/eliottcassidy2000/each-problem/commit/8d3495d072b0e588d15f65a67653a908edb4f49d), and gives the exact fixed-slope identification which that cancellation alone does not provide.

To embed inside an ordinary strong one-apex tournament, take fixed prefix P and suffix c (binary words, nonempty), set Z(c)=bitwise complement of its reversal in its full width, and use P=Z(c). The weighted cross terms on w in Pwc are
```
P (2^r−1−Rw) + w Z(c) + boundary terms,
```
with cross terms between P,c constant. Consequently F(Pwc)=K+P(w−Rw)+F(w)+boundary, where boundary depends only on the two ends of w. Since the prefix low bit equals the complement of the suffix high bit, those boundary terms also split into symmetric and antisymmetric parts. The actual strong property follows by choosing suffix c ending in 0: P begins in 1, so the apex plus ordered spine has a spanning directed cycle. This construction does not depend on a conjectural two-apex formula. Taking c all zeros makes P arbitrarily large; any distinct slope centers are separated once P>2^r+3 (since 0≤F(w)≤2^r−2, and boundary is bounded). The same reflection decomposition works for any *fixed* exterior, since interactions with fixed bits are affine in w.

## 3. Universal signed center-pivot gaps

For r=2m+1, let the central bit change from zero to one. Pair contributions involving that bit give the exact difference
```
Delta F = sum_(d=1)^m a_d (1−b_(m−d)−b_(m+d)).
```
All other interactions cancel. The coefficient t_d=1−b_left−b_right is +1 on 00, −1 on 11, 0 on an unequal pair, independently choosable at each distance. The half-gap coefficients a_d/2 are 1,1,2,4,...,2^(m−2) (m=1: just 1). These denominations form a complete interval from 0 to their sum 2^(m−1): start with 1 and each subsequent coefficient is at most 1 plus the previous sum. Both signs are available, so the signed interval in the theorem is exact, and no outside gap is possible at this pivot.

The two variants have the same slope, the same endpoint bits, and hence no exterior correction in the above neutral embedding, for m≥1. For any g≥1 choose m with g≤2^(m−1), write g as a sum of these powers of two, put 00 at the selected distances and unequal pairs at all other distances. The same central arc gives gap 2g at arbitrarily large outer height. To add h unused outer pairs, extend the collar by 2h positions and use unequal pairs on all of them. Their 2^h orientations preserve the exact pivot gap and produce distinct slopes; choose the outer P large enough to separate their count centers. This constructs many independent *centers of a specified gap*, not a common menu having all those gaps at the same center. In particular, the fact that all even gaps occur is not an additive-basis proof for absolute Hamilton counts.

For comparison, the [stable even-palindrome terminal-gap grammar](https://github.com/eliottcassidy2000/each-problem/commit/d852a339095cc402e78bf4e8281d2a3f244472a9) misses half-gaps 3,4,9,10,... at sufficiently large widths. These gaps occur immediately in the odd masked-pivot construction (choose t_d), because the center bit and the entire reflected-pair type mask are now retained rather than requiring all pairs to be equal. This is a change of physical allowed states, not an arithmetic workaround for the same menu.

## 4. Independent finite replay

All exact integer checks: 354,292 distinct ternary words for widths 1..22 with no slope collisions; all 131,070 binary words for widths 1..16 with the stated fiber cardinalities; 87,380 center flips for odd widths 3..17 against the direct pair sum; 2,728 independent symmetric/antisymmetric menu comparisons at odd widths through 11. Pseudocode (ordinary integers):
```
for r in 1..22:
    weights=[2^(r-1-j)-2^j for j in range(r//2)]
    assert size({sum(d*w for d,w in zip(ds,weights))
                 for ds in product([-1,0,1], repeat=r//2)}) == 3^(r//2)
for m in 1..8:
    for b in all_binary_words(2*m+1) with b[m]==0:
        before=F(b); b[m]=1
        assert F(b)-before == sum(a[d]*(1-b[m-d]-b[m+d]) for d in 1..m)
```

**Transfer:** symmetric/antisymmetric reflection is a literal decomposition of the binary quadratic observer, akin to the signed paired-matrix and fixed-carry center decompositions, not a product of two independently movable disjoint intervals. The old [dyadic block Fourier law](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/05-knowledge/results/chanpak_one_apex_joint_subsquare_root_gap_and_dyadic_residue_20261210.md) mixes corrections mod powers of two; the present formula preserves an exact integer difference. The next decisive question is to control its midpoint at a prescribed target, or to realize two *independent microscopic* menus without changing their slope. The theorem shows that, for fixed outer frame, changing the antisymmetric pattern cannot do that uniformly as exterior height grows.
