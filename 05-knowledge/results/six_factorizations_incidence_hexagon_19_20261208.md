# Six factorization sheets, two quadratic channels, and the mod-19 hexagon

## The count is in fact an incidence matrix

Fix a perfect matching M in K6. There are 8 choices of a perfect matching N sharing no edge with M (inclusion-exclusion: 15-3·3+3-1=8). Their union is a 6-cycle; its complement is a triangular prism. A perfect matching of the prism uses either three rungs, or one rung and the unique remaining edge on each triangle. A prism edge factorization cannot use all three rungs, because the residual triangles have odd length. The three one-rung choices partition its edges. Thus a pair M,N extends uniquely to a factorization. Each factorization containing M has four choices of N, giving 8/4=2; the flag count is 15·2/5=6. Two factorizations can have at most one matching in common by uniqueness of pair completion. The map from a matching to the pair of factorizations containing it is therefore a bijection onto the edges of a *second* K6.

This reuses the archive's [syntheme calculation](s6_outer_aut_88.out), [conic/Petersen dictionary](../../04-computation/experiments/s44c_audit_20261018/REPORT.md), and [Moore 3→5 hinge](moore_3_5_15_interpolation_hinge_spc_20261208.md). The action on the two six-sets is the classical outer S6 correspondence (see [Cameron](https://cameroncounts.github.io/web/talks/19/g2d2l4.pdf#page=17)). A useful refinement is to distinguish a factorization F in the second K6. The other five give 10 edges; disjointness of their two-factorization labels, specifically not disjointness of the original perfect matchings, is exactly Petersen KG(5,2). Its 15 edges split into five sets of three by the omitted factorization. This is a rooted bridge from the six factorization sheets back to the earlier 3,5,15 calculation.

## The number 9/4 is a literal quadratic-channel ratio

Let B+ have column e_i+e_j at the matching labelled by {i,j}; let B− have column e_i−e_j in a chosen edge frame. The matrix products are independent of those frame choices:
    
    Q = B+ B+^t = (n−2)I + J,
    L = B− B−^t = n I − J.

Keep the common constant coordinate separate and put W = {f: sum f_i=0}. One full compare-and-return multiplies W by n−2 for the sum channel, and n for the contrast channel. For the six sheets the comparison R=L Q^−1 on W is 3/2. Two independent centered slots give R⊗R=9/4; two sequential comparisons give R²=9/4 as well. There is an exact interpretation of the old regrouping 6/(8/3): if the numerator stays at the one-pass signed weight 6, the two-pass unsigned baseline in those units is 4²/6=8/3. This gets a genuine identity for the budget, not an assumption that the 8 disjoint mates here were a tensor rank.

Another proof: sum over all unordered pairs of (f_i−f_j)^2 and (f_i+f_j)^2. The cross term sum_{i<j} f_i f_j equals −||f||²/2 on W. Consequently the signed and unsigned energies are n||f||² and (n−2)||f||², although the count of pairs and the endpoint marginals agree. This recovers the old idea of measuring overlapping pieces against the independent model. It is analogous to, not a derivation of, the arithmetic exponent in the [matrix multiplication preprint](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex). In particular these quadratic maps are blind even to reversal of individual oriented edge frames. A matrix-multiplication application would have to save the third marked contact and exhibit compatible trilinear restriction or packing maps; this Gram identity by itself does not compress a multiplication.

A useful three-contact test: give each matching a sign ε_ij and use column e_i+ε_ij e_j. Rephasing a sheet changes incident signs but preserves the four triangle products on a K4. Their product is +1; exactly three are independent. Over R the Gram has a kernel exactly when all triangle products are −1: nullity demands f_j=−ε_ij f_i along every edge, so the triangle conditions are necessary and sufficient by transport from one chosen root. This separates a true phase cancellation from the second-moment size, and gives eight relative signs on the quartets rather than an assumed global common frame.

## Same hexagon, different marked return

With E(x)=x/2 and O(x)=(3x+1)/2 we have E^6(x)=x/64 and O^6(x)+1=(3/2)^6(x+1). The latter uses the center −1; for 3x−1 the center is +1. The two pure branch words have binary legality x=0 and x=−1 mod 64, respectively, so residue independence is not an integer itinerary claim. The ratio 3/2 is exactly the six-sheet comparison operator on W. It is not the ratio of the odd and even slopes, which is 3 for one step.

    3³−2³=19,
    3³+2³=35=5·7,
    (3/2)^6−1=(5·7·19)/64.

Thus 19 is a genuine +1 cubic return, while 5 and 7 have −1 after three comparisons and +1 after six. These are the only odd primes on which the centered odd six-step comparison is the identity for all addresses. The even six-step comparison is identity exactly at 3 and 7, the odd prime divisors of 2^6−1=63. The unique common odd prime is 7. At 19, the even lap is x→11x (0 fixed, six 3-cycles); the odd lap is identity. The permutation signs on the whole field, and the quadratic characters of the two slopes, are both +1: it is a *phase* distinction, not an opposite Legendre sign. The old [Snaky / mod-19 geometry](hadwiger_nelson_mod19_tournament_20261208.md) supplies the identical unmarked hexagonal footprint.

The difference is visible immediately at the next precision. With odd center subtracted, O^6≡1+5·19 mod 19²; E^18≡1+16·19 mod 19². Both are first-order nontrivial and then lift by the binomial theorem. On units modulo 19^k, the odd-lap slope has order 19^(k−1) and the even-lap slope has order 3·19^(k−1); the same is the order on the full address space. The original one-versus-three laps are only the first digit.

## The return on six labels becomes a different return on six factorizations

Pick one multiplicative coset of the six Eisenstein units mod 19. E³ on it is multiplication by 12, a 6-cycle g. E^6=g² acts as two triples on the six residues, but on the six factorizations it acts as a single triple and three fixed labels. Indeed a transposition fixes no factorization: if it moves a matching, the matching and its image share the edge disjoint from the swapped pair and cannot be in one factorization; matchings fixed by the swap all contain the swapped pair. Hence the outer map interchanges a transposition and three disjoint transpositions. The cube g³ is three transpositions upstairs, so the cube downstairs is one transposition. Preservation of order six forces cycle type 3+2+1 downstairs; squaring yields 3+1+1+1.

The three fixed matchings under g² are precisely the three equivariant pairings between the two moving triples upstairs. Their images are the three edges of the triangle on the fixed factorization labels downstairs. This is a concrete map turning three matching phases into a tournament triangle, not an identification of 19 residue sites with six factorization sheets. The odd six-step identity induces the identity on both.

Finite tournament side test: a tournament invariant under 3+1+1+1 is exactly a four-vertex tournament with its marked vertex replaced by an oriented triangle. Invariance forces each external contact to be uniform across that triangle. Comparing the two hexagon readings gives the following labeled counts (not isomorphism classes):

| Return on six labels | Free arc orbits | Histogram H : number |
| --- | ---: | --- |
| 3+3 (residues) | 5 | 9:8, 45:24 |
| 3+1+1+1 (factorizations) | 7 | 3:48, 9:8, 15:24, 27:24, 33:24 |

Replay: generate the orbits of unordered pairs under the displayed permutation; assign one of two orientations to a representative, propagate, and use H(v,S)=sum_{u in S, v→u} H(u,S−{u}), H(v,empty)=1, summing over starts. All displayed counts are multiples of 3 because nontrivial relabeling acts freely on ordered spanning paths. This is a restricted sector of Chan–Pak: the outer map does not preserve unrestricted path counts, but it exposes which four-vertex attachment a marked six-vertex return can represent.

## The adjacent board explains 37

The elementary K_n pair calculation works even without a matching-factorization interpretation. At n=2a its multiplier is a/(a−1), and the positive cube-return numerator is a³−(a−1)³=3a²−3a+1, the centered hexagonal numbers. Thus n=4,6,8 give 7,19,37. At n=8 use comparison 4/3, *not* the actual Collatz slope 3/2. On the unmodified Collatz clock at 37 the even and odd centered six-step slopes are 11 and 27, inverse elements of order 6; inversion on nonzero centered addresses interchanges them. In contrast at 19 the odd slope is identity. The even return 11 on both fields is forced by 64·11−1=703=19·37=T_37. An Eisenstein reading of the same identity is N((3−2ω)(4−3ω))=N(6−23ω)=703 for ω²+ω+1=0; it brings the old 23 marker in without making it a Hamiltonian-path theorem. See [the existing joint 19/37 orientation clock](prime_clock_orientation_19_37_20261208/README.md) for the different parity bits and the common CRT register.

The reusable principle: count incidence flags to find the sheets; compare the sum and contrast channels on the same marked sheets; only then iterate the return or transport it through a change of labels. Neither a shared footprint nor a matching quadratic budget licenses dropping that relative phase.
