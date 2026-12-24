# Any fixed reverse depth has an exact finite Collatz sieve

Fix a forward horizon T and a reverse depth R. At each observed odd Collatz site, including the start, ask whether that site itself or any odd predecessor within R accelerated steps is below the original positive odd integer. These are true common-future certificates. The surviving density at every fixed T,R is the exact rational output of a finite dynamic program. For t>R the necessary state is only the total forward valuation and the observed endpoint modulo 3^R. This extends the [depth-two sieve](https://github.com/eliottcassidy2000/math/commit/7c376d5226d0b6eb859ac0cf5be3cb4376848e9d) without assuming greedy predecessor choices remain optimal.

## A finite reverse exponent bank

For d reverse steps with positive exponents a_1,…,a_d (starting at the observed endpoint y), let E_i be their partial sums, E=E_d and c_0=0, c_i=2^a_i c_(i−1)+3^(i−1). The possible predecessor is

    x=(2^E y−c_d)/3^d.

The word is admissible iff the numerator is divisible by 3^d. Reducing this condition successively modulo 3^i gives the earlier integrality conditions because subsequent multipliers are powers of two. Every reverse step from a positive odd integer then gives another positive odd integer. If y is divisible by 3 there is no positive-depth predecessor.

For y coprime to three there is a path of depth d whose exponent total is at most 4d−2. At each nonterminal reverse step, the least allowable exponent is 1 or 2. If its predecessor is divisible by three, increase that exponent by two: the new predecessor equals four times the old one plus one, hence is a unit. The last step needs no such correction. This only supplies a bound, not an optimum.

The scaled subtractive term satisfies
    c_d/2^E = Σ_(i=1)^d 3^(i−1)/2^E_i ≤ (3/2)^d−1.
For y>2[(3/2)^d−1], increasing E by at least one makes the predecessor larger than every predecessor with the smaller E, regardless of c_d. For equal E the largest c_d wins. Hence the least depth-d predecessor for all sufficiently large y is determined by a finite table indexed by y mod 3^d: enumerate words of total ≤4d−2, pick the least E and then greatest c_d satisfying the congruence. This works independently for every d≤R.

## Forward sieve and density

A surviving start has no forward drop, so all its observed y are ≥n. At fixed T, sufficiently large n has V_t≤floor(log₂ 3^t) at every surviving depth by the growth comparison in the one-predecessor note. Each forward valuation word has affine numerator 2^V_t y=3^t n+c_f, and its residue update for new exponent a is y→2^(−a)(3y+1) modulo 3^R. For a reverse table entry (E,c_d), the compared predecessor has slope 3^(t−d)2^(E−V_t) as a function of n. A slope below one excludes the word for large n; a slope above one does not. Equality requires t=d and E=V_t, and is decided by c_f−c_d<0. Store the exact short word through t≤R for these finitely many boundary tests. After that no slope equalities occur.

For each initial residue mod 3^R count the admissible dyadic words by the displayed transitions, and weight a word of total valuation s by 2^−s/3^R relative to odd starts. The dyadic prefix law and independence from 3^R follow by CRT. With fixed R, transitions can be implemented in O_R(T²) arithmetic operations: for each new total and old ternary residue, group old totals by a modulo the order of 2 modulo 3^R; the bounds on old total are intervals and use running prefix sums. The finitely many initial boundary levels are absorbed in the R-dependent constant.

## The third reverse depth

At d=3 the initialization and the depth-1 and depth-2 filters leave the same mass as the depth-two bank. The later levels differ. Exact unresolved masses at T=8,10,20,40 are approximately .042995877, .030975342, .008672202, .001295479. For T=10 the value is exactly 27405/884736, compared with about .031450060 at depth two. The T≤8 calculations were replayed on full combined residue periods, using actual odd iterates at large representatives and the bounded predecessor enumeration, not just slope comparisons.

This is exact for the specified finite observer, not a density of divergent orbits, and it provides no pointwise proof of Collatz. The [Plasma block analysis](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1130-L1172) concerns sampling and conditional variance. Here the residue register is a deterministic finite control, so no random independence of actual integer trajectories is assumed.
