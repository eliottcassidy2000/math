# A secant patch produces a square-root family of off-line Clebsch norms

The [fixed-sum five-slot short shell](https://github.com/eliottcassidy2000/math/blob/b4ca67e306928b59cbc0b4e1f076de3cc0f4254c/05-knowledge/results/cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) shows that rational lines account for sums of two squares and bounds the entire off-line count by O_ε(D^(2/3+ε)). It exhibits one primitive off-line ray of norm 110. That ray sits in a two-parameter integral secant patch whose set of norms below D has order exactly √D, all with primitive witnesses and five distinct coordinates outside a finite list of slopes. These norms are not sums of two squares. The exponent is for this patch only.

## Two skew lines give the patch

Use P=(2,−2,3,−3,0) on one rational line and Q=(u,v,−u,0,−v) on a skew rational line. Both have sum and cubic sum zero. Put A=ΣP_i²Q_i=−5u+4v and B=ΣP_i Q_i²=5u²−2v². On their secant the cubic is (up to 3) st(As+Bt), for points sP+tQ, so the third point is

    R=BP−AQ=(2B−uA, −2B−vA, 3B+uA, −3B, vA).

Its half squared norm is the binary quartic

    F(u,v)=325u⁴−70u³v−169u²v²−28uv³+52v⁴.

The two vectors P,Q are independent for real (u,v)≠0. Also A=B=0 forces u=v=0: substitute v=5u/4 into B to get 15u²/8. Hence F is positive definite, uniformly comparable to max(|u|,|v|)^4. The point u=v=1 yields (7,−5,8,−9,−1) and F=110, identifying the patch with the original primitive example.

## The exact obstruction and primitive witnesses persist

Choose coprime positive u,v≡1 mod 3630 (3630=30·121). Then F≡110 mod 121, giving v_11(F)=1. Since 11≡3 mod 4, the value cannot lie on any rational line's two-square norm image.

The vector R is primitive. At 2,3,5, the congruence to the (1,1) example supplies the unit coordinate vA. If any other prime divides all entries, the fourth coordinate forces B=0 modulo that prime and then A=0 since Q is nonzero by coprimality. The displayed substitution shows that cannot occur outside 2,3,5. Each of the ten coordinate equality equations is a homogeneous quadratic and is not identically zero, since the (1,1) example has distinct coordinates. Their finitely many real slopes can be excluded at a cost O(H) in a box [1,H]². The usual Möbius count in the coprime residue class leaves ≫H² parameter pairs. For instance the total is asymptotic to H²/3630² times ∏_(p∤3630)(1−p^(−2)); the error is O(H log H) for the fixed modulus by truncating the elementary divisor sum.

## Distinct norms, not just distinct vectors

F is nonsingular: for F(x,1) and its derivative modulo 11, successive nonzero remainders (ascending coefficient order) are (5,8,3), (7,8), (7). In particular its discriminant is nonzero. Choose H a small fixed multiple of D^(1/4), so all of the above norms are at most D. The positive definite quartic case of [Stewart–Xiao, Lemma 2.4 and (1.9)](https://arxiv.org/pdf/1605.03427) bounds the total number of parameter pairs giving a nonessential value by O_ε(D^(3/8+ε)). An essential value has all integer representations in one orbit under the form's finite rational automorphism group. Thus a constant fraction of the ≫√D chosen pairs give distinct norms, even after imposing the congruence and primitive exclusions; the trivial O(√D) lattice bound gives the matching upper order for this patch. No equidistribution of represented integers in progression is being invoked.

Alternatively, for an elementary √D·D^(−ε) lower bound, F(x,1) is irreducible over Q (no linear root mod 7, and the attached replay excludes the finite 108 possible positive quadratic factors). For a root α and β=325α, β is integral and the norm of 325u−βv is 325³F(u,v). A fixed norm m allows O_ε(m^ε) principal ideals by prime-ideal factorization. For one ideal, compared to a chosen representative, all possible unit ratios have bounded conjugates independent of m: F is positive definite and each nonreal factor measures max(|u|,|v|) up to a positive fixed constant. There are only finitely many such algebraic integers in the fixed Minkowski lattice.

For m a sufficiently large slot center, each selected d≤D inside the original short-shell bound gives five distinct positive indices m+R_i and total 5T(m)+md. This gives a substantial secondary family, not unrestricted Pollock coverage and not an improved upper bound on all off-line values.

[Replay](https://github.com/eliottcassidy2000/math/blob/4834d7841ebec5ba832725ef7ac2d1cd9da1c828/03-artifacts/scripts/hadamard_pollock_clebsch_offline_quartic_replay_20261211.cjs): 1,529 primitive coprime input pairs, all giving distinct norms and distinct coordinates in the tested box, plus the optional factorization audit.
