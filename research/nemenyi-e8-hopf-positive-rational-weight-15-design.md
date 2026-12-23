# Positive rational-weight 15-design on rays of the same rank-16 ten-sheet lattice

2026-12-23. Extends the [2400-shell Hopf seven-design repair](https://github.com/eliottcassidy2000/math/commit/afd56d40b5e047bf5b9ef2daca76b1208fc2ff56) and the independent positive 11-design compiler. No equal weights, minimum cardinality, or fixed shell of the ambient lattice is asserted.

## The four-orbit base 7-design

In the ten-coordinate simplex model of the Hopf S8 base, coordinates satisfy Σa_i=0 and Σa_i²=10/9. Choose the four signed permutation orbits in the following table. The notation a repeated value occurs the indicated number of times. Weights are total orbit weights, divided equally among its members.

| representative | orbit size | total weight |
|---|---:|---:|
| (-6,-1,-1,-1,-1,-1,-1,4,4,4)/9 |1680|2592/3575|
| (-1,-1,-1,-1,-1,1,1,1,1,1)/3 |252|875/5148|
| (-4,-4,1,1,1,1,1,1,1,1)/6 |90|19456/225225|
| (-9,1,1,1,1,1,1,1,1,1)/9 |20|1863/100100|

All four lie on the stated sphere. The weights are positive and sum to one. Their full signed-permutation orbits have 2042 sites. To verify a 7-design, average any polynomial of degree ≤7 under S10 and global antipodal sign. Its restriction to the hyperplane and sphere is a polynomial in symmetric power sums, with p1=0 and p2 constant. The only nonconstant even-degree generators required up to degree6 are p4,p6,p3². It therefore suffices to match precisely these three scalar expectations.

The exact table is

| orbit | p4 | p6 | p3² |
|---|---:|---:|---:|
| first |230/729|6550/59049|100/59049|
| second |10/81|10/729|0|
| third |65/162|1025/5832|25/81|
| fourth |730/729|59050/59049|6400/6561|
| sphere |10/33|50/429|1600/34749|

Here the sphere moments use the 9-dimensional unit sphere with ten unit-coordinate directions having pairwise dot −1/9 (the radius normalization is already absorbed). For a_i⁶ the expectation is 15/(9·11·13). For two distinct coordinates with ρ=−1/9, E a_i³a_j³=(9ρ+6ρ³)/(9·11·13), from the nine one-cross and six three-cross pairings; summing the ten diagonal and ninety off-diagonal terms gives the stated p3². Multiplication of the four orbit rows by the displayed rational weights matches the sphere row exactly. Antipodality eliminates all odd-degree terms. This proves the base 7-design.

## Four E8 fiber shells give a 15-design

In each reference E8 fiber use the normalized norm-2,4,6,8 shells, with total weights

| squared norm | number of vectors | total weight |
|---:|---:|---:|
|2|240|347/37800|
|4|2160|16/175|
|6|6720|81/200|
|8|17520|2336/4725|

All weights positive, exact sum one. Verified by exhaustive integer enumeration of the ordinary E8 shells, and EXACT rational moments: every degree ≤14 even monomial pattern allowed by permutation and even-sign symmetry passes (51 patterns, no failures). Odd total degrees vanish by antipodality. For reproducibility, scale coordinates by 2 and enumerate integer vectors z with Σz_i²=4N, all z_i even or all odd, Σz_i≡0 mod4. This is exactly E8 at squared norm N. The moment of exponent tuple e of even total 2j in shell N is

    (Σ_{z in shell} Π_i z_i^(e_i))/(|shell| (4N)^j).

Moment of a unit S7 vector is zero if any exponent odd, else Π_i (e_i−1)!!/(8·10·...·(8+2j−2)). Invariance under even sign flips makes any mixed-parity pattern zero automatically. The retained patterns are all integer partitions of j=1,...,7 doubled and zero-padded to eight entries (44), plus all-odd exponent tuples

    1,1,1,1,1,1,1,1
    3,1,1,1,1,1,1,1
    5,1,1,1,1,1,1,1; 3,3,1,1,1,1,1,1
    7,1,1,1,1,1,1,1; 5,3,1,1,1,1,1,1; 3,3,3,1,1,1,1,1.

The weights were obtained by solving the unit normalization and coordinate moment equations at degrees 8,12,14, then independently tested on *all* 51 patterns; no invariant-theory assumption about E8 is needed. Thus the four-shell rule is a positive rational-weight spherical 15-design on S7. Pseudocode for exact replay:

    for N in (2,4,6,8):
      shell[N] = []
      recurse coord 0..7, remaining squared norm 4*N,
              parity fixed 0 or 1, sum of coordinates mod4 tracked
      at end append iff norm remainder 0 and sum mod4 0
    assert shell lengths == [240,2160,6720,17520]
    for e in the 51 representative patterns:
      actual = sum(w[N]*Fraction(sum(prod(z[i]**e[i] for i in range(8))
                    for z in shell[N]), len(shell[N])*(4*N)**(sum(e)//2))
                    for N in (2,4,6,8))
      expected = 0 if any(e[i]%2) else
                 Fraction(prod(double_factorial(i-1) for i in e),
                          prod(8+2*j for j in range(sum(e)//2)))
      assert actual == expected

All shell enumeration and comparisons use integer or reduced-fraction arithmetic.

## Composite cubature on the same rational lattice rays

The earlier ten-sheet Clifford Hopf map S15→S8 supplies the uniform base and the conditional uniform S7 measures. For any base a in the table, set

    R_a=(9/10) Σ_i a_i R_i,   P_a=(I+R_a)/2,

where R_i=2P_i−I are the ten reflection matrices. Their simplex anticommutator identities give R_a²=I and P_a a rank-eight projector. All are rational as operators on the ambient rank-sixteen rational lattice. Choose any original sheet i for which a_i>−1; then P_i P_a P_i=(1+a_i)P_i/2, so restriction of P_a maps that sheet by a nonzero similarity onto the new fiber. Transport the four-shell E8 rule through that similarity and normalize each vector to unit length.

Every selected ray is rational (normalization does not change the ray; the projector is rational and input E8 vectors integral). A multiple of its original rational representative belongs to the ACTUAL positive rank-sixteen lattice, not merely an abstract rational space. We do not require the multiples to have the same norm.

For a linear functional on S15, the conditional spherical moment of even degree 2j on a fiber is a constant times ||P_a x||^(2j), a polynomial of degree j in the base a. The fiber rule matches it through 2j≤14, and the base rule integrates it exactly for j≤7. Every odd moment through degree15 is zero by antipodality. Polarization then yields all polynomial moments of degree ≤15. Thus the composite is a positive rational-weight spherical **15-design** on S15 with at most

    2042·(240+2160+6720+17520)=54,398,880

sites, counted with both antipodes. The construction is explicit but not intended as a cardinality optimum; if repeated rays occur, their positive weights may be combined.

The degree upgrade is two genuinely separate corrections: the base needs two further signed permutation orbits to match degree6 symmetric invariants, while each fiber needs two further radial shells to match primitive higher moments. Neither a scalar power sum alone nor the original minimum shell can substitute for both.

## Historical cross-links

- [THM-4000 six-to-eleven machinery](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/05-knowledge/results/six_to_eleven_number_machinery_thm4000.out): the two E8 shell counts 240/2160 become the initial two rows of an exact four-shell correction.
- [October MRB tree moment bridge](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/05-knowledge/results/session31_mirror_mrb_20261022/tree-moments/TREE_MOMENT_BRIDGE.md): full-object moment reconstruction distinguishes a finite moment certificate from an all-order kernel. The present construction is finite-degree exact only; it says nothing about evaluating MRB.
- [Mondrian 24-unit seam](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/research/mondrian-24-aspect-exclusions-and-24-unit-seam.md): equal cardinalities do not imply a common action; here signed permutation weights and actual Clifford fiber transport are both explicit.

Compare the peer [positive metric and shell](https://github.com/eliottcassidy2000/math/commit/d0fe9787395af38d24a70a0cfd5ad0696f4cdcfa) and [all-order tight fusion-frame converse](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4). No assertion about a minimum spherical-design size, equal weights, or arithmetic shtuka existence.
