# Two marked Chowla cube banks: the exact interval threshold

The [ordered-cube tournament observer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9892e4be36089dda94d3b7c5ea22caed89104026/notes/heraclitus-chowla-ordered-cube-tournament-mark-two-banks-20261215.md) gives two banks of translated nondegenerate cubes whose responses determine the marked root orientations up to the s-bit Pascal kernel. The test was inspired by Vojdanovski's [public interval cube definition](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/Chowla/Paper/Interval.lean) and its use in the [Ordinary Chowla proof guide](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/PROOF.md). Here the question is how short the common finite interval can be, using exactly two fixed step lists. All binary statements here are unconditional and do not prove GRH, Chowla, or the existence of an absolute shtuka.

Let m_s be the minimum sum of s positive **odd** steps whose 2^s subset sums are all distinct. For s≥2 the exact smallest nonvacuous interval length H>s for two such translated banks to cut the ambiguity down to dimension s is

    H_s = 2^s−1 + m_s − s.

Only one bank needs odd steps. The dyadic bank (1,2,4,…,2^(s−1)) is optimal as the other bank. Negative steps do not improve the span: replacing a negative step by its absolute value simply translates the complete ordered cube.

## Why the odd-step minimum is exact

For two lists let F(T),G(T) be the products of T^h−1 over their steps, with spans d_F,d_G. Their translated rows are the degree-<H multiples of F and of G in F₂[T]. Their intersection consists of multiples of their lcm. Writing g=deg gcd(F,G), this gives rank

    (H−d_F)_+ +(H−d_G)_+ − (H−d_F−d_G+g)_+.

Below the larger span there is at most one effective bank, and no bank alone has rank H−s when H>s: each span is at least 2^s−1. Once both can contribute, the formula is at most H−g. The multiplicity of T−1 in a bank is Σ_i 2^v₂(h_i), which is at least s and is s exactly for an all-odd bank. Thus achieving the s-bit kernel requires one all-odd bank, g=s, and H≥d_F+d_G−s. The span lower bounds give the claimed threshold. For attainment the dyadic polynomial is exactly (T−1)^(2^s−1), and an all-odd polynomial has exact multiplicity s at T−1, so the gcd has degree s with no other factors. The row span then consists of all degree-<H multiples of (T−1)^s, exactly as for the intrinsic ordered cube tensor. Keeping s initial orientations still removes the remaining ambiguity.

## An infinite family, and the exact first orders

Start from (1,5,7,9), span 22. If the current span is S, append S−3 when S is even and S−4 when S is odd. The new step is odd and greater than every previous step. A new collision would require a difference of old subset sums equal to S−k, with k=3 or 4. Subtracting such a difference from S makes k a combination of the old steps with coefficients in {0,1,2}; conversely every such combination gives a difference. Neither 3 nor 4 can be represented: the single step 1 can contribute only up to 2 and every other step exceeds 4. This remains true under every extension. The construction thus gives

    m_s ≤ (7/6)·2^s + 7/2 − (−1)^s/6   (s≥4),

so two fixed banks suffice by H=(13/6)·2^s−s+O(1), rather than an interval on the scale of 5^s.

A lower bound uses the same step polynomial over C instead of F₂. Because all subset sums are distinct, its plus-sign version ∏(1+z^h) is the full interval polynomial 1+z+…+z^S minus its holes. At z=i, all odd factors have magnitude √2, while the interval polynomial has magnitude at most √2. Therefore m_s+1−2^s≥2^(s/2)−√2 (and m_s≡s mod 2).

The finite enumeration gives:

| s | m_s | H_s | one optimal odd list |
|---:|---:|---:|:---|
| 2 | 4 | 5 | 1,3 |
| 3 | 9 | 13 | 1,3,5 |
| 4 | 20 | 31 | 1,3,5,11 |
| 5 | 41 | 67 | 1,5,7,9,19 |
| 6 | 78 | 135 | 1,5,7,9,19,37 |
| 7 | 153 | 273 | 1,5,7,9,19,37,75 |
| 8 | 302 | 549 | 1,5,7,9,19,37,75,149 |

To reproduce optimality, enumerate increasing odd steps bounded by the known span in the second column. Keep a bitset of the subset sums; appending h is allowed precisely when its shift by h has no intersection with the original bitset. With r remaining slots and next allowed odd h, the remaining span costs at least r·h+r(r−1), which cuts the search. A separate binary row elimination checked H_s and H_s−1 for all seven orders; the earlier interval has one extra degree of ambiguity beyond the s-bit kernel. The displayed infinite family is not claimed optimal beyond these orders.

## What transfers, and what does not

The [dyadic Pascal address decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the pure (T−1)-power bank; the [archived Fibonacci address construction](https://github.com/eliottcassidy2000/math/blob/0856bbcf1d56b75bc86128cbe5d3acb1b0751ca4/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) suggests recording subset addresses distinctly rather than using collapsed counts; [relational vs quotient marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) suggests retaining the s root-edge pins. The result reduces finite reconstruction cost on a common marked address system. It does not derive the source's analytic estimate or replace its test polynomials by unlabeled tournaments.
