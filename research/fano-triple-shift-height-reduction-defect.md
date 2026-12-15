# The Fano triple gives an exact common-flag height defect

This is a finite marked diagnostic, not a construction of an absolute shtuka. It combines the [archived integral Fano lift](https://github.com/eliottcassidy2000/math/blob/6be868e3e6c84522ae8af346d034fd2fe0e6ccbb/05-knowledge/results/balanced_p2qr_fano_carry_planar_jacobian_20261209.md) with the common-flag specialization of the [CP-108 height laws](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex). The former already knew the exceptional determinant. The new part is its exact detection in shift space, including the height loss at every prime-power depth in a finite length model.

## A common flag reads weighted bases

Let all columns use one flag U with integrable score X, with the same score law over each field K. Let beta_j shift the threshold on column v_j, and let r be their full column rank. Scan columns in decreasing order of beta, selecting each new independent one. A skipped column contributes no new part to the join: it is a combination of earlier columns and its cut U^(b-beta_j) is contained in their cuts. The selected independent directions form a direct sum. Integrating the excess over the reference step r 1_{b<0} therefore gives
```
J_K(beta) = r E[X] + max_{K-bases B} sum_{i in B} beta_i.
```
Greedy is optimal by the usual basis exchange argument, or by maximizing every prefix rank in the weight order. In particular J_K(1_S)-J_K(0) reads the rank of exactly S. A common centered noise has no effect on this height. This is the same-flag case, not a claim that arbitrary distinct flags admit classical joint scores.

## Seven columns and one exceptional interval

Use the columns 100, 010, 001, 110, 101, 011, 111, in that order. Denote by T={4,5,6} the three pair columns. Their determinant is -2 and they have a unit two-by-two minor. All other three-column determinants are 0 or ±1, and any four columns span modulo 2: a two-dimensional space over F_2 contains only three nonzero points. Thus active column sets have different ranks over Q and F_2 exactly when the active set equals T. Every one- and two-column test matches, with all shifts. The seven-column height gap is precisely
```
J_Q(beta) - J_F2(beta) = [min_{i in T} beta_i - max_{i not in T} beta_i]_+.
```
The rational and characteristic-two profiles differ by one integrated unit only over the interval bounded by the last outside column and the first inside column. Equivalently, condition on the common score and count thresholds where the active set equals T; translating that threshold interval by the score changes no length. At odd characteristic the entire height profile agrees with Q. If the same construction is made over algebraic closures of finite fields, these prime-field column labels are fixed by Frobenius. This does not ensure a common all-prime rank profile.

In the finite model over Z/p^k, use normalized module length (image length divided by k) at each active set, and average over the common score as above. For a rank-r_S active integral matrix with nonzero Smith factors d_i, its image via reduction has length sum_i (k-v_p(d_i))_+, directly from Smith normal form. Each nonexceptional set here has all Smith factors 1. At T, the factors are 1,1,2, so at p=2 the difference from rational rank is exactly 1/k. The same displayed height gap is therefore multiplied by 1/k, or remains unchanged if one uses unnormalized lengths and compares against k times the rational rank.

## Which source test this isolates

The annotated Project 11 module [RankDefects, gap_bounds, original P.M60654:29–37](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/LocalEstimate/RankDefects.lean#L85-L98) controls join loss and meet gain through a simultaneous defect bound. In the elementary model take the rational span of columns 4 and 5 for one input, and the line of column 6 for the other. Their rational meet is zero, but their reduced meet at 2 has dimension one. Conversely the reduction of their rational join has dimension three, but their reduced join has dimension two. Individual pairs of marked lines never see it. This makes a two-input lattice test whose first argument must already be a constructed join.

The annotated [PrimeArithmetic length comparison](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/LocalEstimate/PrimeArithmetic.lean#L94-L116) evaluates both lattice expressions on the same sampled witness before comparing relative lengths. The finite model shows why substituting separately preserved line or pair ranks for that expression-level test is unsafe. It neither supplies that sampled witness nor identifies CP-108's axioms with the released construction.

Exact replay: enumerate the 35 triple determinants; the only magnitude-two determinant is {4,5,6}. Compare maximum basis weights at all 5,040 orders of (-3,-2,-1,0,1,2,3) and all 2,187 shift vectors in {-1,0,1}^7. All 7,227 comparisons match the formula, with no difference at 3 or 5. These checks supplement the proof for all real shifts.
