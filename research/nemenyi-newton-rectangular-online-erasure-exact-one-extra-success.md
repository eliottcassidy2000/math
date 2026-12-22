# Online simultaneous rectangular Newton erasures cost exactly one extra success

2026-12-22. Complements the [offline exact consecutive optimum](https://github.com/eliottcassidy2000/math/blob/fcb1710e19fe13692730dddd7fa459bd525ee2fd/research/nemenyi-newton-all-prime-rectangular-consecutive-optimum-every-erasure-budget.md) and [the separate single retained unit-minor online model](https://app.slack.com/archives/C0CR5PHT4LR/p1797949138124329). Here addresses can be chosen adaptively without a fixed finite bank. A flag erases the entire returned row. No address can be attempted twice, and no successful row need be discarded. At most E erasures; success means the retained RECTANGULAR rows generate Z^m, not that some m of them are a unit basis.

**Theorem.** For m>=2 the exact worst-case adaptive number of physical reads is

    m+E          for E=0 or 1,
    m+E+1        for E>=2.

This is deterministic minimax, even allowing randomized policies against an adversary observing the attempted addresses. For fixed m an explicit polynomial in E upper bound on the required address height is also available. The fixed finite bank requirement is not assumed here.

## Upper bound: maintain only one unit of local rank defect

Let v(x)=(binom(x,0),...,binom(x,m-1)). After i successful rows, for 1<=i<=m, maintain

    rank_Fp V_i >= i-1 for EVERY prime p.

Distinct integer addresses always give rank i over Q, since their first i columns have nonzero Vandermonde determinant

    D_i = product_(a<b)(x_b-x_a) / product_(k=0)^(i-1) k!.

Only finitely many primes can have rank<i, namely some divisors of D_i. Suppose i<m. At each deficient prime, the maintained rank is exactly i-1, and among the Newton rows v(0),...,v(m-1), which are a unit triangular basis, at least one lies outside the current span. Choose one such x_p at each deficient prime. By Lucas, v(x) mod p depends only on x mod p^k for p^k>=m. The Chinese remainder theorem thus supplies a common infinite progression of candidate addresses with v(x) outside the old span at EVERY deficient prime. Pick any not previously attempted. On an erasure, try another unused lift of the SAME prescription. On success every formerly deficient prime gains one dimension; all other primes already have rank i. Hence the invariant advances to i+1. The first success is automatic.

After m successful rows every deficient prime has rank m-1. Apply precisely the same finite-prime lift once more; the (m+1)-st success repairs all deficits simultaneously. The retained rectangular lattice then has full rank and no nontrivial Smith factor. This requires at most m+1 successful reads and E erasures. Unlike a global square minor, the new row does not have to complete every prime using the same old m-1 rows.

For E=0 query consecutive rows. For E=1 start an interval far enough above zero, grow toward one end, and switch permanently to the other end after the first flag (if the first attempted row is erased, simply restart a fresh interval). Always retains a consecutive m-set after m successes, so m+E suffices.

## Lower bound: two flags veto every last square completion

The trivial rank bound requires m successful reads and an adversary can spend E flags, giving m+E. Suppose E>=2. Deny the first E-2 attempts, then allow m-1 successes. Any bank of exactly m successful Newton rows spans Z^m iff their determinant has absolute value one. The ordered Vandermonde ratio

    abs det = product_(a<b) (x_b-x_a)/(b-a)

equals one iff the ordered addresses are consecutive, since every factor is >=1.

Given the existing m-1 distinct successful addresses, there are AT MOST TWO possible new addresses completing a consecutive m-set. Erase any attempted such completion; if a different address is attempted, allow it as the m-th success. There are at most two erasures needed to veto all winning completions. At the m-th success the rows therefore do not span. Spend any remaining flags on the next attempts, then allow success. This forces all E erasures and at least m+1 successes, regardless of the policy. If a policy stops or never offers a noncompletion it has already failed the required task. No repeated address is available to evade the veto. The argument also applies pathwise to randomized policies with an adaptive flag adversary.

Hence m+E+1 is exact. In contrast, with a single unit minor and no discard, two flags can make success impossible; allowing rectangular rank creates exactly one extra-success escape.

## Polynomial height for fixed dimension

The CRT in the online algorithm can be expensive, but is polynomial in E for each fixed m. Let C_m=product_(p<m) p^(ceil(log_p m)-1), omitting exponent zero. At stage i the required modulus divides the product of the relevant prime-power periods, hence is at most C_m rad(D_i) <= C_m |D_i|. If H_i=max(1,all previously attempted addresses), then |D_i|<=H_i^binom(i,2) at the moment i rows are retained (use the actual retained-row height, which stays fixed through any subsequent flags). Among the first m+E+2 lifts at least one remains unused. Thus we can bound the next retained height by

    H_(i+1) <= max(H_i, C_m(m+E+2) H_i^binom(i,2)),

and the same bound covers the erased candidates at that stage. Start with H_1<=m+E+2. Inductively H_final=O_m((m+E+2)^d_(m+1)), where d_1=1, d_(i+1)=1+binom(i,2)d_i. This is a deliberately coarse explicit guarantee, not an optimal-height claim for the online setting. In the offline model the much stronger exact linear height already holds.

## Finite policy replay

Independently tested the rank-defect algorithm by taking the smallest unused suitable address (rather than CRT reconstruction) on every possible flag sequence for m=2..5,E=2..4: 634 terminal histories. For each retained row bank, factored differences to get a finite superset of deficient primes, then performed exact modular Gaussian elimination (Lucas evaluations). The maximum reads always attained m+E+1. The worst maximum addresses in these small cases were:

    m\E     2    3    4
    2       5    7    9
    3      11   14   26
    4      26   47   83
    5      43  258  319

Replay specification: at each node with i successes, for every prime dividing any previous pair difference compute rank modulo p. Find the least unused x whose row increases every rank that is less than min(i,m). Branch on success and, budget permitting, flag. Stop once i>=m and all candidate-prime ranks equal m. Distinct nonnegative addresses and first i Newton columns certify that all omitted primes are good. All 634 branches terminated within the asserted budget. No claim of optimal height from this greedy experiment.

## Three historical connections

* [Lonely-runner unimodular CRT carry minor](https://github.com/eliottcassidy2000/math/commit/d3ff219e702560a952385ed8d6a954f75b69e34c): simultaneous full rank of a physical interval can sometimes be certified by one unit minor. Our rectangular online escape precisely relaxes that missing minor, maintaining one codimension at every prime instead.
* [Chan–Pak and Tribonacci screened modulus short-window avoidance](https://github.com/eliottcassidy2000/math/commit/6cb3a400f5b822bba8b28499718f0d1eb8e82266): isolates a finite set of marked triple determinants before combining local decisions. Here the finite list is the actual bad-prime set of D_i and the successful CRT candidate pays each independent rank obligation.
* [Rectangular binomial Smith residue-pair realization](https://github.com/eliottcassidy2000/math/commit/65d632accc3e6c2d8f0dd898cff42f92e726bc04): local nested ranks can survive even though no single globally minimizing assignment exists. Here successive row choices retain the actual defect rank at each prime; one extra success removes the final local obstruction.

This is a precise online all-prime rectangular saturation theorem. It is not a construction of absolute shtuka; fixed-size/height-constrained online bank optimization remains distinct.
