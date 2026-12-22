# Repeated rainbow support tariffs: eventual signed-design period and the (8,4) exception
2026-12-22. Continues [all-codimension divisible tariff](https://github.com/eliottcassidy2000/math/commit/070e97ec319ec6d6e59e5a0190cac1dcef5540f1) and Erdős's penultimate packing work. Distinct supports and repeated supports are different oracles.

## Exact eventual reduction to a finite congruence optimization
Write m=d+s, require q rainbow witnesses for every partition into d nonempty parts. Repeated support multiplicities w on d-sets. Let A be the inclusion matrix rows (d-1)-sets T, columns d-sets S, with A_TS=1[T⊂S]. One-block partitions require Aw>=q1. Put M=binom(m,d), R=binom(m,d-1), q=(s+1)a+b (0<=b<s+1). Every feasible bank w=a1+x gives integer signed x with Ax>=b1. Define mu_b=min sum x over this signed system. The minimum exists: feasible constant x=1, and sum x>=bR/d by summing the inequalities. Fix any minimizer x_b. For sufficiently large a, w=a1+x_b is nonnegative and all multi-nonsingleton partition constraints hold because their rainbow count P strictly exceeds s+1, and the added slack is a(P-s-1). There are finitely many partitions. Thus for EVERY m,d, eventually
OPT(q)=aM+mu_b.
This is a general exact eventual periodic-affine law; the residue optimizations are finite-dimensional signed covers, not asserted solved here.

When d<=s+1, apply [R. M. Wilson, A diagonal form for the incidence matrices of t-subsets vs. k-subsets, Theorem 3](https://www.sciencedirect.com/science/article/pii/S0195669813800467/pdf#page=6) with t=d-1,k=d,v=m. A vector b1+y is in the integral column lattice of A iff for each j-subset J, 0<=j<=d-1,
sum_{T⊃J} y_T ≡ -b binom(m-j,d-1-j) (mod d-j).
Here y_T>=0 is the one-block slack. Define sigma_b as the minimum total y subject to these congruences. Because each y may be reduced modulo L=lcm(1,...,d), minimizers have 0<=y_T<L, an explicitly finite search independent of q magnitude. Wilson gives an actual signed integer x for each feasible slack, and summing Ax=b1+y gives d sum x=bR+sum y. Consequently
OPT(q)=(qR+sigma_b)/d for all sufficiently large q.
The actual eventual period in the additive defect is a divisor of lambda0=lcm_{0<=j<d} (d-j)/gcd(d-j,binom(m-j,d-1-j)), since all congruences depend only on q mod lambda0. The fractional lower qR/d is attained eventually exactly for q≡0 mod lambda0; hence lambda0 is the minimal period of that defect (with zero set considered). This is stronger than period s+1; lambda0 divides s+1. No finite threshold claimed in general beyond the constructive test on x.

## Complete robust tariff at the first affine-plane instance (m,d)=(8,4)
Here s=4, M=70, R=56, lambda0=1. Lower OPT(q)>=14q. There are 30 affine Steiner quadruple systems on eight labels; two have disjoint supports:
A=[29,43,54,71,90,108,113,142,147,165,184,201,212,226]
B=[30,45,51,75,85,102,120,135,153,170,180,204,210,225]
(bit masks on labels 0..7). Their union gives exactly 28 supports and at least two rainbow choices in every four-partition; its complement gives 42 and at least three choices. Complement A alone gives 56 and four, whole bank gives 70 and five. All 1701 four-partitions enumerated directly, minimum counts exactly 2,3,4,5. Since every integer q>=2 is a nonnegative combination of 2,3, adding these banks achieves **OPT(q)=14q for every q>=2**, no asymptotic exception in this specific robust regime.

For q=1, the degree bound 14 is far from enough. Fix two singleton labels; the bank induces a graph on the other six, and every nontrivial bipartition must be crossed, i.e. it must be connected. Thus each of 28 link graphs has >=5 edges; each support contributes to six such links; total >=ceil(140/6)=24. More generally for d-2 singleton labels the link on s+2 labels must be q-edge-connected, giving the lower bound binom(m,d-2) max(s+1,ceil(q(s+2)/2))/binom(d,2).
A verified 25-support bank meets every partition:
[180,89,209,210,51,23,102,177,120,101,226,170,116,197,147,75,216,142,15,58,78,149,45,156,169].
So q=1 lies in {24,25}. Any tight 24-bank has each vertex degree exactly12: sum of the seven pair-link sizes incident to it is 3 times its vertex degree >=35. Sum vertex degrees is96, so equality12 everywhere. Consequently every vertex touches one link of size6 and six of size5; exceptional link pairs form a perfect matching. All other links are six-vertex trees. This sharply constrains the remaining search; a restricted global-pair-flip construction was exhausted without success, not a proof of nonexistence. The 25-support bank was found by stochastic search and independently checked; no reliance on a failed search for the lower bound.

## Archive routes
- [Petersen binary trap affine-plane incidence](https://github.com/eliottcassidy2000/math/commit/213fd8a307eae0f2914f3565056bfd2d9d143b5b): actual affine-plane incidences, not raw population, distinguish the two complementary banks.
- [Paley elliptic apex-link mixed connectivity](https://github.com/eliottcassidy2000/math/commit/3ca1935d111af44aa7e078f364c706510688d9e8): physical link cuts give a stronger lower than the aggregate degree average.
- [Two-bank Smith residue fingerprints](https://github.com/eliottcassidy2000/math/commit/4f84c2b31937aaebdffbe934a969f968cfd52ee1): minimum width depends on an entire congruence ledger, here precisely Wilson's slack congruences rather than just total divisibility.

Combinatorial costs only, not actual Moore-57 or other numbered conjecture resolution.
