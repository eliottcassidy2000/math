# The first blue-metagraph shortcuts: exact count and a mod-four phase

December 10, 2026. This uses [the edit-quotient metric](metagraph_blue_edit_metric_pair_discrepancy_diameter_20261210.md), [Weil's two radii](https://github.com/eliottcassidy2000/math/commit/b41f34c175c49efc59f6ba1146ad3cde21ff15ad), and [Hadamard's nearest-relabeling Poisson process](metagraph_nearest_relabel_poisson_gumbel_20261210/README.md). It counts unordered pairs in the local labeled orientation chart that become strictly closer in the quotient, and separately counts the first identified pairs.

Let X be the center in the M-coordinate orientation cube, M=binom(n,2). Suppose its nearest nonidentity action g is a transposition at distance D≥5, and every other nonidentity action is at distance at least D+3. Put S=X△gX, m=(D−1)/2, L=M−D. On S the induced coordinate permutation π has m two-cycles and one fixed coordinate. Let T be the number of coordinates moved by π outside S, i.e. T=2(n−2)−(D−1). Define
    P(x,y)=1+2x+x²+2y+y²,
    F_m(a,b)=[x^a y^b](1+x+y)P(x,y)^m.
The first shortcut radius is r=floor(D/4)+1. In that ball:
- If D=3 mod 4, the number of unordered shortcuts is F_m(r,r)/2. Every shortcut saves exactly one.
- If D=1 mod 4, exactly F_m(r,r)/2 shortcuts save three; the number saving one is
      (4m F_(m−1)(r−1,r−1)+2(L+1)F_m(r−1,r)+T F_m(r−1,r−1))/2.
No other savings occur, and this ball is still injective. At the first collision radius (D+1)/2 the number of distinct identified unordered pairs is binom(D,(D−1)/2).

## Exact budgeting in a Hamming chart

Write two representatives at masks a,b relative to X, |a|,|b|≤r. Only g can improve their distance in this ball, since any improving action h must satisfy d(X,hX)<4r≤D+3. The two competing distances are |a△b| and |S△a△π b|. Write subscripts S and O for the inside and outside of S, let e=2r−|a_S|−|b_S|, d=|a∩b|, and t_S=|a_S∩π b_S|, t_O=|a_O∩π b_O|. Direct subtraction gives
    shortcut gain = 4r−D−2(e+d+t_S−t_O).
Here t_O≤floor(e/2), and if r is one smaller the right side cannot be positive. In the stated radius the remaining width 4r−D is 1 or 3.

At width 1, the cost in parentheses must be zero. Both masks have weight r in S, and a∩b=a∩πb=∅. Therefore on each swapped pair of coordinates either a alone is nonempty, b alone is nonempty, or both are empty. This gives P; the fixed coordinate gives 1+x+y. Ordered counts are symmetric under exchanging a,b, since g is an involution, so divide by two.

At width 3, cost zero gives the same count, now saving three. To get cost one, the possibilities are:
1. e=0. Exactly one swapped coordinate pair has one a-mark and one b-mark, in any of four ways. (A double use of the fixed coordinate costs two.) This gives 4m F_(m−1)(r−1,r−1).
2. e=1. The inside weights are r and r−1. The smaller mask may use no outside coordinate or any one of the L outside coordinates. There is no inside overlap of either kind. This gives 2(L+1)F_m(r−1,r).
3. e=2. The outside overlap on the relabeled comparison must be one and the direct overlap zero. Each mask therefore has one outside mark, at the two distinct sites of a moved outside pair, and both inside weights are r−1 with no overlaps. This gives T F_m(r−1,r−1).
Larger e costs at least ceil(e/2)>1. This enumerates all shortcuts. Injectivity holds here because 2r<D.

At the first collision radius, only g can identify two points by the triangle inequality and the assumed distance gap. The points of B(X,(D+1)/2)∩B(gX,(D+1)/2) are exactly the subsets of S of sizes (D−1)/2 and (D+1)/2. There are no outside flips: they would increase the sum of the two distances by at least two. The involution g bijects these two size classes, so the number of pairs is the claimed binomial coefficient.

## Sharp size of the first wave

Write τ=1/√2 and H=4+2√2. With x=y=τ, the probability weights from one factor of P give mean (1/2,1/2), covariance matrix Σ with diagonal √2/2−1/4 and off-diagonal −1/4, and det Σ=(2−√2)/4. The finite-support lattice is full since it includes (0,0),(1,0),(0,1). Fourier inversion near zero and the Gaussian expansion (with a uniform gap from one away from zero) give the two-dimensional local limit at any bounded displacement from the mean. Thus for either (a,b) of bounded displacement from (m/2,m/2),
    F_m(a,b) ∼ (1+2τ)P(τ,τ)^m τ^(−a−b)/(2πm√det Σ).
The two principal coefficients above each have a+b=m+1, hence are asymptotic to C H^m/m, where C=(2+√2)/(2π√det Σ).

In the random tournament D=n−(2+o(1))√(n log n), so m∼n/2 and L∼n²/2. At D=3 mod 4 the total first-wave count is ∼C H^m/(2m). At D=1 mod 4 it is ∼L C H^m/m, since the one outside mark term dominates the other terms (each is O(m) or O(T) times the common coefficient scale). Consequently the mod-four phase changes the first-wave multiplicity by a quadratic-in-n factor after its common exponential scale is removed. Almost every shortcut in the larger phase saves only one. Both waves remain rare as a fraction of chart pairs: log fraction = −(1/2+o(1))n log n, since r∼n/4 and the ball volume is asymptotic to binom(M,r).

The assumed distance-gap event holds with probability tending to one. Weil's bounded-differences reduction excludes all nontransposition actions below n with high probability, while Hadamard's Poisson limit has an almost surely positive gap between its top two points. Its normalization turns a fixed gap of 2 in the original distance into o(1), so the nearest transposition is isolated by more than 2 with high probability. Moreover D mod 4 is asymptotically fair between 1 and 3 and independent of the normalized Gumbel location: mark the extreme process by the parity of (D_ij−1)/2. For disjoint endpoints the conditioned binomial tails on either parity sublattice are asymptotically half the original tail, uniformly under bounded shifts. Indeed adjacent masses have ratio 1+o(1) around an extreme threshold and the boundary mass is o(tail); the same holds on intervals of any fixed positive extreme-window width. The overlap factorial moments are still negligible by the unmarked bound. Thus the Poisson process has independent fair parity marks, and the selected minimum inherits the same phase law.

## Exact controls

A direct affine-cube replay used 15 synthetic involutions with D∈{5,7,9,11} and distinct choices of fixed or swapped outside positions. It enumerated every pair in the first shortcut and collision balls. For D=5, L=2, T=2 there are 86 savings of one, five savings of three, and ten first collisions. For D=9, L=2, T=2 the corresponding counts are 2880,224,126. For D=7, independently of the tested outside choices, the counts are 51,0,35.
