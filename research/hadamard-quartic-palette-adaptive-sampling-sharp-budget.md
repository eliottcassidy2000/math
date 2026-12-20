# Adaptive quartic samples: sharp polynomial cost replaces the single-bank barrier

A [single fixed two-relator bank](https://github.com/eliottcassidy2000/math/blob/9df07535ba6667ed0cab69b7e03652e36e2d21bd/research/hadamard-quartic-palette-one-probe-sampling-barrier.md) needs exponentially many pass/fail draws to identify the unknown quartic class. In contrast, if the bank may change between draws, the sharp worst-case draw budget, up to absolute constant factors, is
[
 Theta(Mp^{12D+2}),qquad M=(p+1)/2 .
]
Each draw samples a fresh tuple and returns only whether both relators pass. The bound permits adaptive arbitrary banks with any number of named generators, assumes known p and D, and asks constant error (say ≤1/3) for each class. The upper bound needs only eight-generator banks.

## A single sample has a bounded total information budget

Fix any bank and let P_0 be its generic baseline, obtained by substituting the generic rank for every independent-coefficient Fourier tuple. Dependent coefficients are untouched. Then every class c has Bernoulli mean P_c=P_0+Δ_c, Δ_c≥0. If the bank does not distinguish any class, its information cost is zero. Otherwise its generic half-rank r and total quartic half-drop H satisfy r≥4H with H≥1. Denote by a_f the half-drop at quartic f, and by j_c≤4 the number of roots of f seen in the ordered orbit of class c. The exact formula gives
[
 Delta_c=p^{-4}(p-1)j_csum_{fin c}
             ig(p^{-D(2r-2a_f)}-p^{-2Dr}ig).
]
Every a_f≤H, there are at most H quartics, and 2r−2a_f≥6H, so (sum_cDelta_cle 4p^{-3} H p^{-6DH}). The zero Fourier tuple gives P_0≥p^(−4), and every P_c≤1/2 by dropping one nonzero relator as in the single-bank bound. Consequently
[
 sum_c mathrm{KL}(operatorname{Ber}(P_0),|,operatorname{Ber}(P_c))
 le 2p^4sum_cDelta_c^2
 le C p^{-12D-2}
]
with an absolute C, using H²p^(−12D(H−1))≤1.

Now run the entire adaptive decision rule in a fictitious null experiment where each selected bank returns its generic-baseline Bernoulli draw. The chain rule for KL, in the direction null to each fixed c, bounds the sum of full transcript divergences by C times the total sample cap times p^(−12D−2). The algorithm outputs class c with probability at most 1/3 under the null for all but at most three c, but with probability at least 2/3 under c. Data processing, or Pinsker on that event, gives an absolute positive divergence for those classes. More uniformly at least M/2 classes have null output probability ≤2/M, which yields the linear lower bound as M grows; for the finitely many smaller M use a two-class null comparison with at least one null output probability ≤1/2. Private randomization is included in the transcript. This proves the lower bound with no restriction on single-bank size.

## Log-free upper bound by elimination

Use the companion singleton selecting bank for each class. Its Fourier baseline is common across these banks: every nonzero rational pencil member has rank eight, and all independent coefficients are generic except at the selected quartic roots. In particular its pass probability is O(p^(−4)). The selected excess is bounded above and below by absolute constants times p^(−6D−3), independently of whether the class is harmonic. Bernstein's inequality therefore distinguishes null from selected for one such bank at error ε with O(p^(12D+2) log(1/ε)) draws. The score of each bank may be divided by its own known excess to compare selected and unselected cases.

Put all classes in a balanced knockout bracket with bye slots if necessary. In round j, compare the two class means via their singleton banks with error at most ε_j=c·2^(−j) that the true class loses, conditional on reaching that match. (When neither is true, either answer is fine.) The sum of ε_j is below 1/3 for suitable absolute c. At most O(M/2^j) matches occur at round j, each costing O((j+1)p^(12D+2)) draws, so the total deterministic cap is O(Mp^(12D+2)). The lower and upper bounds match. This separates an exact-probability oracle from physical pass sampling in the finite palette setting; it says nothing about prime adjacency.

## Without feedback: exactly one extra logarithm

If the draw banks must all be selected before seeing any outcomes, the sharp budget is instead
[
 Theta(Mlog M,p^{12D+2}).
]
For a fixed bank, the preceding sum-of-divergences bound also works in the forward direction, class to null, since P_0≥p^(−4) and P_0≤1/2. With a uniform class prior and a predetermined sequence of N banks, the average forward KL to the product baseline is at most CNp^(−12D−2)/M by additivity. This bounds the mutual information between the class and the entire report: the average KL to any proposed null law is the mutual information plus the KL of the report marginal to that null. Fano's inequality requires Ω(log M) mutual information for constant classification error; small M follows by the two-class bound. If the predetermined schedule uses private randomization independent of the unknown class, condition on the schedule and apply the same bound.

Conversely, give each singleton bank O(p^(12D+2) log M) draws. Test each class against its known baseline and use the one selected outcome; a union bound over the M concentration events gives constant error. Thus feedback helps by exactly a log M factor in physical sample count, even though the exact-oracle generator-cap savings follow iterated logarithms instead. Both costs here allow unlimited generator size per bank.
