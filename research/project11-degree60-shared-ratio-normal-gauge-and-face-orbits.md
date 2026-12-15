# Degree-60 Witt faces after affine gauge, and their exact orbit limit

This combines [Hadamard's all-order shared-axis lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b9a96ef2512e691c073491cd631c01cb9c23d64/notes/project11-degree60-witt-line-shared-axis-hensel.md), [Cauchy's full donor Hensel graph](https://github.com/eliottcassidy2000/math/blob/330d27c9dd807d78bbc2f344258b918a14b40fe3/research/project11-degree60-general-donor-hensel-graph.md), and [the four-face non-gluing theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md). The quotient removes two gauge choices, and the face obstruction propagates from the named quartet to every non-axis line in its residue grid.

## One face: the ratio already classifies its normalized donor

Use S=W(F_(5^5)), R=Z₅ and σ the Frobenius, with the same basis 1,Y,…,Y⁴. For the phases 0,21,27 write a donor Y'≡Y mod 5 and its unit difference D=(σ−1)Y'. Define ρ=(σ²Y'−Y')/D, so s=ρ−1=σD/D. All formulas are valid over S/5^m as well. Base affine changes Y'↦aY'+b (a≡1,b≡0 mod 5) preserve ρ. Conversely if two ratios agree at precision m, the quotient of their unit differences is fixed by σ at that precision, hence is a base unit a≡1. Their donors now differ by a base constant b≡0. The fixed ring is exactly R/5^m, as seen coordinatewise in Witt digits. Thus every ratio has exactly one affine representative with coefficients of 1,Y equal to 0,1. This fixes u₀=u₁=0 in Y'=Y+5Σ u_iY^i.

**Intrinsic ratio test.** A candidate s≡1 mod 5 is a donor ratio minus one iff Norm(s)=1 and Tr(D)=0 for one (equivalently any) Hilbert-90 solution σD=sD with D≡1. Both conditions make sense at each truncation. For direct reconstruction take trace-one η, P_j=∏_{i<j}σ^i(s) and D=Σ_{j=0}^4 P_j^(-1)σ^j(η). Norm one makes the index shift cyclic, giving σD=sD, and D≡1 by the choice of η. Two such unit solutions differ only by a base unit, so trace zero is intrinsic. Additive image of σ−1 equals the trace-zero module: modulo 5^m this follows from the fixed-ring kernel size and trace surjectivity, and integrally from the same rank statement modulo 5 and Nakayama. Solve (σ−1)Y'=D, adjust a base constant to obtain Y'≡Y, and normalize the affine gauge. Norm one alone does not warrant a donor.

## Exactly one extra digit separates temporary ratios from actual lifts

For the normalized donor chart put a=u₂, b=u₃, c=u₄. The full divided determinant G=D_line/25 is a restricted integral power series with G≡−b+2c² mod 5 by Cauchy's theorem. For each a,c there is one Hensel solution b=B(a,c), and differences in b are carried to differences in G with a unit multiplier. Congruent a,c give congruent B; the nonzero rank-four minor supplies the unique normalized first arm.

At m≥2 the donor coordinates a,b,c live modulo 5^(m−1). The line at precision m only requires b≡B(a,c) mod 5^(m−2). Therefore:
- all normalized donor ratios at m: 5^(3(m−1));
- ratios admitting the line at precision m: 5^(2(m−1)+1);
- ratios that lift to precision m+1: exactly 5^(2(m−1)), the same as those extending to an all-order line.

Thus the four original formal parameters become **two ratio parameters** after affine gauge, and exactly four-fifths of passing finite ratios at any m≥2 disappear at the next precision. The ratio at level m is itself an exact identifier of the normalized donor at level m, so the transient is not due to redundant donor labels. The replay checks the counts (125,125,25) and (15625,3125,625) at m=2,3 by exhaustive ratios. This classification is only for the supplied one-face moving-arm model.

## The non-axis quartet obstruction is an orbit statement

Hold the residue z-coordinate fixed, so within one slice the phase labels are one class modulo 3. After subtracting the constant z and scaling the first coordinate by x, its points form the grid (u,t)∈F₅*×F₅, with u=2^j and t=j mod 5. A line through two grid points has either an axis direction or the form u=a+b t, b≠0. Each non-axis line contains exactly four grid points; there are 20 such lines. Frobenius shifts by h≡0 mod 3 act by (u,t)↦(2^h u,t+h), transitively and freely on these 20 lines by CRT in moduli 3,4,5. The named quartet (0,21,27,18) is the line u=1+t in this representation.

For **the same lifted pair of coordinate elements**, simultaneous collinearity for one set of phase labels implies simultaneous collinearity for every translated set, because Frobenius transports the whole marked point set and its line. Therefore Hadamard's impossibility modulo 25 for that one quartet, even under arbitrary corrections in the degree-60 ring, holds for all 20 non-axis quartets in any fixed slice. In contrast, each of the 80 non-axis triples lifts individually, since every face is a translate of one of the four analyzed faces. The four choices of omitted point give four disjoint orbits of triples, each of size 20.

At most one such orbit can be collinear modulo 25 for a single lifted pair. If two passed, translation would put the two faces on the same residue quartet. They share two points with a unit second-coordinate difference, so in the local affine plane their common line is unique even modulo 25. This would make the prohibited quartet collinear. An all-order solution for one face attains the limit: **exactly 20 non-axis triples out of 80** can be made collinear at once in the slice, and the same lift makes those 20 collinear at every precision. Axis lines are excluded from this count. The result is a local marked orbit limitation, not a failure of all conceivable changes of frames across primes.

## Archive comparisons

- [Mixed-odd Collatz branch-conjugacy monodromy](https://github.com/eliottcassidy2000/math/blob/bd3918dd56dd229d9dafeb992450dcf125da8569/research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md): quotient by a common conjugacy only after both marks have been fixed; here ratio equality determines the whole affine gauge orbit.
- [Rank-one Hall terminal traces](https://github.com/eliottcassidy2000/math/blob/a82396b3b09a3c0242d6919b2833978bfeb78991/research/erdos600_hall_rank_one_boundary_components_scalar_traces_20261214.md): a scalar trace suffices in a specific rank-one boundary. The extra trace-zero criterion here is exactly what distinguishes a multiplicative solution from an additive donor.
- [Marked depth clock at an actual prime-ending switch](https://github.com/eliottcassidy2000/math/blob/f927b4579dc9a1c4dd55f8123afa49f7a409aa27/research/hardy_gilbreath_actual_prime_switch_depth_clock_20261214.md): labels must identify the same continuation. This Witt calculation quantifies how a finite passing ratio can have a one-step deadline.
