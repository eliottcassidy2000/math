# The adaptive boundary rate has a sharp large-budget expansion

December 10, 2026. [Euler's Gaussian–exponential boundary](https://app.slack.com/archives/C0CR5PHT4LR/p1796885712803689) and [Gauss's retained-score queue](https://github.com/eliottcassidy2000/math/commit/ab5daa3954afcbfc0774c092c1f69b70063f6ced) identify its waiting-rate constant as sqrt(2) κ ρ_b, where ρ_b is the best same-sign single-symbol energy divided by the full energy. Here is a sharp large-b evaluation:
    ρ_b = 1/2 − 10/(3b) + 7/b² + O(1/b³).
For all sufficiently large b the exact optimal screening symbol consists simply of **every informative pure split of one chosen sign**, with no interior split. This is a global grouping of word/split cells targeting one candidate. Depth tends to infinity first at each b, as in the boundary theorem.

## Full energy, including its first lower-order terms

Use the [run formulas](harmonic_collatz_phase_endpoint_blind_exact_tv_alphabet_20261210.md). Set E_r=sum_u c_(u,r)^2; the full weighted square is S_b=sum_r E_r/binom(b,r). The pure counts, all of magnitude one, give E_0+E_b=6b−10 for b≥4. Writing the two-B-run word A^ε B^i A^j B^k A^h with ε∈{0,1}, i,j,k≥1, h≥0, its coefficient is a signed monomial z^p w^q times (w−z)^3 with
    p=ε+i+j−2,   q=k−1+h,   p+q=b−3.
For p=0,1,2 there are respectively 1,3,5 choices of (ε,i,j), and b−2−p choices for (k,h). For q=0,1,2 there are q+1 choices for (k,h), and 2b−5−2q choices of (ε,i,j). Thus these words give 12b−27 at r=1 and 22b−59 at r=b−1, by squaring the coefficients 1,3,3,1. They give 41b+O(1) at r=2 and 60b+O(1) at r=b−2.

For the one-B-run words the endpoint tallies for b≥5 are:
    word family                 E_1          E_(b−1)
    B^i A^h                     2             b+2
    A B^(b−1)                   4             0
    A B^i A^h                   4b−11         b+1
Indeed B^i A^h has two low boundary contributions of magnitude one, and its high count is one for each i except the last, where the overlap has magnitude two. In A B^i A^h, the low degree-one coefficient has magnitude two except at i=1 (magnitude one), and the high degree b−1 has magnitude one except at i=b−2 (magnitude two). The degree-two coefficient from the (w−z)^2 term of the latter family adds b+O(1) to E_2; exceptional overlaps and the other one-run types add O(1). Only boundedly many one-run words have a nonzero coefficient at degree b−2, again read from their support pairs. In total,
    E_1=16b−32,   E_(b−1)=24b−56,
    E_2=42b+O(1), E_(b−2)=60b+O(1).
All coefficients are uniformly bounded. At any fixed distance from either edge there are O(b) words with nonzero coefficients; at all other indices there are O(b²). Thus the contribution from r=3,4,b−4,b−3 is O(1/b²); for 5≤r≤b−5 bound every denominator by binom(b,5) and sum over O(b) indices to get O(1/b²) as well. Therefore
    S_b = 6b+30+116/b+O(1/b²).
The coefficient 116 comes from −88 in (E_1+E_(b−1))/b and +204 from the two degree-two edges.

## Why the pure screening symbol is exactly optimal for large b

Both pure columns separately sum to zero (specialize both letters to 1 in the full commutator). Since their nonzero coefficients have magnitude one, exactly 3b−5 pure cells have each sign. Taking all of either sign gives energy 3b−5, with unit weights.

For any competing same-sign group let a be the number of pure cells selected, and let x,w be the magnitude sum and background weight of its interior cells. If w=0 its energy is a. Otherwise x/w≤M/b, since the coefficients are bounded by a fixed M and interior binomial weights are at least b. Also x²/w≤B uniformly in b, by Cauchy–Schwarz and the bounded full interior energy just computed. Its energy satisfies
    (a+x)^2/(a+w) − a
      ≤ [a(2M/b−1)+B] w/(a+w).
For a above a fixed constant and b sufficiently large the right-hand side is nonpositive, so including interior cells cannot improve on the pure part. For bounded a the total energy is at most a+B by Cauchy–Schwarz and eventually loses to 3b−5. This proves the exact optimum energy 3b−5 for all sufficiently large b. Dividing by the expansion of S_b and expanding yields the stated ρ_b.

Thus the asymptotic exponential waiting rate approaches κ/sqrt(2), with a quantified correction from the nearest two interior columns. This is a parameter calculation in the symbolic experiment, not a claim about actual Collatz orbits.
