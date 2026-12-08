# Three ways to read a binary clock

## 1. The square is a codec, not a dynamical conjugacy

For a labelled adjacency matrix A, the diagonal has n loop bits. Each unordered off-diagonal pair has independently neither arrow, either oriented arrow, or both. Thus the unrestricted digraph space uses exactly n² bits. A deterministic clock on all n states is a much smaller sector: exactly one 1 in every row, n^n matrices; a permutation clock has exactly one 1 in every column as well. Fibonacci's state shift on pairs modulo m is a permutation of m² states; the marked initial pair selects one orbit. Reduction mod m is not a well-defined deterministic clock on scalar Fibonacci values alone (e.g. initial 1 occurs with two different successors mod 3).

There are three distinct archive charts:

1. [Session 89](../session89_consecutive_tournament_pairs_20261028/README.md): read the two strict triangles as two independent orientations on the same n labels. One joins the n diagonal bits, now spokes to a new marked vertex. This gives ordinary tournaments of orders n and n+1, since C(n,2)+C(n+1,2)=n². The coordinate map does not intertwine arbitrary relabelling. Session 89 identifies precisely when an invariant orientation anchor repairs this on a subgroup.
2. The [repaired staircase codec](../../../04-computation/tiling_square_s325.py): an n×n square is formed by free chord tiles from **framed** tournaments on n+2 and n+1 vertices. The spans 1 on the fixed Hamiltonian paths are not bits. In the older notation measuring by larger tournament order N, the staircase indices are N−2 and N−3, not tournament orders. Use the corrected upper coordinate (i,j−1) in zero-based labels, not (i,j−2), which loses the smaller tiling's distance-two cells.
3. [The reflexive shared-path chart](../third_cover_binary_tilings_20261117/README.md): at one order n, impose A_ii=1 and directed chain entries A_(i,i+1)=1, A_(i+1,i)=0. The remaining (n−1)(n−2) bits are two independent n-vertex path tilings. Literal pairing by a metagraph move adds constraints; it is not arbitrary independent gluing. The prescribed loops are not Hamiltonian steps.

These charts preserve bits, not walks or the conjugacy class of the adjacency operator. In particular ordinary matrix powers count walks, while tournament Hamilton paths require injection of every vertex. For a functional clock the determinant det(I−zA) is exactly the product of (1−z^d) over its directed cycles of length d: order transient vertices by distance from the cycles and eliminate the triangular transient block. The unmarked determinant discards every attached in-tree and the initial phase. This is the precise line between the [Pisano clock](../pisano_all_bases_least_return_20261207/README.md) and a general binary graph. The square codec alone does not preserve either determinant or marked period. [Session 234](../session234_digraphs_20261109/PROOFS.md) illustrates this sharply: permitting reciprocal arcs lets the unrestricted graph attain 7 and 21; loops alone change neither Hamiltonian count.

## 2. K6−P6: an arithmetic evaluation mod p, with a prime-power law

Use THM-4653's proven normalizations, M_q=−Σ_(a,x) χ(ax(x−1)(x−a)) t(a)t(x), t(x)=Σ_y χ(y(y−1)(y−x)), and V_q=q(q−1)W_q with W_q=−ε M_q+7+13ε−2εq, ε=χ(−1). The [original packet](../paley_k6p6_adjoint_weight3_level32_20261014.md) gives the exact graph-to-trace reduction; the [McCarthy–Papanikolas](https://arxiv.org/abs/1205.1006) comparison is to a modular trace and is not needed below.

For q=p^f, p odd, let h=(q−1)/2 and C_i=binom(h,i). Then:

    −M_q−1 = ε Σ_(i+j≤h) (−1)^i C_i² C_j³ C_(i+j)   (mod p),
    −M_(p^f)−1 = (−M_p−1)^f                        (mod p).

These give W_(p^f) ≡ 7+14ε+ε(−M_p−1)^f and compute V_(p^f) mod p^(f+1) using a prime-field sum or its binomial table alone. Examples: M_3=0, M_9=58 and M_27=1152 give corrected residues 2,1,2 in F_3; M_5=10, M_25=−1542 and M_125=−4790 give 4,1,4 in F_5. This is genuinely uniform in extension degree and does not prove the full conjectural newform equality.

**Derivation.** Reduce the integer sums into F_q, where χ(x)=x^h, including x=0. Summation of a monomial kills every exponent except positive multiples of q−1=2h, where its value is −1. (The constant sums to q=0.) Summing y in y^h(y−1)^h(y−a)^h gives t(a)=−εD(a), D(a)=Σ_i C_i² a^i. The convolution Σ_a a^h(x−a)^h t(a) similarly selects just a^(2h), leaving E(x)=Σ_j (−1)^j C_j³ x^j. Hence M_q≡ εΣ_x x^h(x−1)^h D(x) E(x). The only relevant degrees in this last summation are 2h and 4h. The leading term contributes −1 to M_q; the degree 2h coefficient before the factor ε is the displayed signed sum. For the extension law, apply Lucas's binomial congruence. The digits of h are all H=(p−1)/2. Nonzero C_i and C_j force all their digits ≤H, so i+j has **no carry**, and C_(i+j) requires the digit sums ≤H separately. The sign factors digitwise since p is odd. The whole sum is therefore the f-th power of the prime-field sum, and ε=χ_p(−1)^f. The absence of carries is the elementary reason one characteristic-p factor remains. A next genuine step is to quantify the first mixed digits in a higher p-adic congruence, or establish the archived hypergeometric descent over F_(q²).

## 3. Mahler–Collatz: a rational shadow can only use one residue coset

Use the repo's [carry interface](../mahler_carry_interface_20261014i.md) and [bounded entry and periodic-run theorem](../mahler_collatz_sources_logarithmic_memory_20261014.md). The classical motivating condition is [Mahler's](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6416420BFE33A5DDC3DAB6EA358C2B0B/S1446788700005371a.pdf/an-unsolved-problem-on-the-powers-of-32.pdf): a positive real ξ with {ξ(3/2)^n}<1/2 at every n. Let A be a positive integral carry source with all-depth strict safety, let z_A be its transported 2-adic Collatz source, and compare z_A with reduced x=u/v (v positive odd). Write v=3^a w with gcd(w,6)=1 and let g(w) be the size of the subgroup generated by 2 and 3 in (Z/w)^×, with g(1)=1. If n_in is the inherited safe-prefix entry time into [−1/2,8/5), set

    B(v) = Σ_(j=1..a) [1+floor(log₂(8·3^j w/5))] + 3g(w).

Then the number h of initial matching bits, i.e. v₂(z_A−u/v), satisfies

    h < log₂(3) · (n_in + B(v)) + log₂(A+1).

One can take the minimum with the repo's original window and factor-complexity bounds. The same argument applies to a common finite safe prefix. On denominators 3^a the denominator part is O(a²), not O(3^a); more generally it is O(a²+a log(w+1)+g(w)). For x with bounded real magnitude and fixed w this excludes rational approximations at precision growing faster than a squared, irrespective of the numerator. It is not a finite irrationality exponent across arbitrary denominators.

**Proof.** Along a shared safe prefix, all actual rational values after entry stay in the inherited window. Write a value as U/d in lowest terms. An even step sends U to U/2 without changing d. For d divisible by 3, an odd step sends it to (3U+d)/(2d), and the reduced denominator is exactly d/3: (3U+d)/3 ≡ U mod 3 if 9|d, and if 3 exactly divides d the denominator's entire factor of 3 drops regardless. Primes of w cannot cancel since 3 is a unit mod w. While d=3^j w with j>0, U≠0 and |U|<8d/5. Within at most 1+floor(log₂(8d/5)) steps an odd step must occur unless matching has already ended, because each even step divides U by 2. The resulting denominator is w after the displayed sum of delays.

Throughout write the rational states as N/v with *fixed* denominator v. Modulo w, the Collatz step sends N to 3^e N/2, since the added e·v vanishes. The initial residue u is a unit mod w, so exactly one coset u⟨2,3⟩ can contain the residues. After reduction to denominator w, divide N by the unit 3^a mod w, which merely rotates that coset. In the window an interval of numerator width 2.1w holds at most three representatives of each residue class. Hence at most 3g(w) rational states are possible at this stage. If the common safe prefix lasts to n_in+B(v), two actual rational states repeat by then. This yields a literal periodic shadow, not a collision of compressed states.

If its first repetition ends at j and begins at i, the matched positive Mahler source agrees at position i with a periodic word of length j−i. The inherited inequality is h−i < (j−i)log₂ 3+i log₂(3/2)+log₂(A+1), hence h<j log₂3+log₂(A+1). If matching ends before the proposed repetition budget we already have the desired inequality. This proves the bound. Any actual rational cycle in this shadow also satisfies 2^d≡3^k (mod w), where d is its period and k its number of odd steps, a necessary clock condition in addition to real safety.

The joint principle is that **a clock must retain the invariants governing the next return**. For the Paley moment that is a no-carry digit constraint, for the rational shadow it is a unit coset plus a decreasing denominator exponent, and for a tournament frame it is the actual two aligned tilings. Neither Mahler's problem nor the all-order Paley modular evaluation is resolved.

## Controls

check.py independently evaluates thirteen prime and extension fields and checks the rational repeat-or-exit budget on reduced window sources through denominator 499. An equivalent JavaScript check ran thirteen fields and 107,171 reduced window sources through denominator 501. The numerical checks are controls for the proofs.
