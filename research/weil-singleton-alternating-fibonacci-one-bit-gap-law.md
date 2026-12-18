# One-bit gap law for an entirely paired Fibonacci verifier

For odd n≥3 there is a repeatable singleton verifier with P=n+4 physical predicates and 2n+4 failure supports, all in complementary pairs. If q=F_n (F_1=F_2=1), its entire multicover function is

    B(k) = 2k + 1_{k not in <q,q+1>}.

In particular its slope is 2, its least eventual period is 1 and its exact onset is C=q(q−1). The construction is an elementary recurrence family, not a global extremal claim or a fixed Rule 30 offset bank.

## Complementary supports and the zero-defect face

Take predicates v_1,…,v_n and four others y,x,c,z. Let Y consist of the odd-indexed v_i and y, and O be its complement. Include the following sets and their complements:

1. Y.
2. For each i≥2, toggle in Y the coordinate v_i and every earlier v_j of parity opposite to i.
3. Replace y by x in Y.
4. Replace v_1 by x and c in Y.

Here a cover assigns a nonnegative count to each predicate and asks every support to sum to at least k. The two complementary supports force total ≥2k; at equality every displayed support is exactly k. Writing a for the mass of v_1 and b for the mass of y, the chain requires each v_i to equal the sum of the earlier opposite-side weights. The pair of chamber sums, starting from (a,0), is updated by replacing one side by the sum of the two, in alternation. At odd n the Y-chain mass is q a and the O-chain mass is F_(n−1)a. The two selector exchanges require x=b and x+c=a. Thus k=q a+b and 0≤b≤a. Balancing the O chamber with z=(q−F_(n−1)−1)a+b is feasible, since F_n−F_(n−1)≥1. This proves the exact-level monoid is <q,q+1>; a=1/q,b=0 also witnesses the fractional optimum 2.

## At most one extra report, even with a shared chain

It is enough to build a cost-2k+1 cover for 1≤k<q: subtract a nonnegative multiple of the exact level q first at any remaining gap. Set v_1=1 and y=x=c=0. In the chain assign v_i its opposite prior sum **minus** a freely chosen bit if i is even, and **plus** a freely chosen bit if i is odd. All masses are nonnegative: an even update sees at least the original seed 1.

The resulting Y-chain mass equals q plus signed independent bits with absolute weights F_(n−1),F_(n−2),…,F_1. Indeed a unit perturbation on step i is initially supported on the updated side; after the remaining alternating shear steps its coefficient on the final updated side is F_(n−i+1). The subset sums of these magnitudes are an integer interval (each successive sorted magnitude is at most one plus the sum of its predecessors); reversing the choices for the negatively signed bits turns the signed sums into a translate of that interval. The interval contains q (all bits zero) and 1 (all even bits one and all odd bits zero, so all later masses vanish). Choose the bits giving Y-chain mass k+1.

The last odd-chain coordinate has mass at least the full O-chain mass, and the seed 1 is separate from it. Thus O-chain mass is at most k. Choose z to bring the O mass to k. Each exchange changes the Y mass by 0 or −1: this holds for the chain updates by the chosen signs, for y→x by equality, and for v_1→x+c by −1. All listed supports therefore have weight k or k+1, as do their complementary partners. This proves the upper bound 2k+1, and the exact-face computation gives equality at gaps. The proof also works with y,x,c omitted and the i=2 gate omitted (it may still be enforced in the cost-2k+1 witness). In that odd-chain variant the two initial weights are independent at exact cost, with generators F_(n−2), F_(n−1); their sum is the q used to reduce the test to k<q. Thus the same one-bit law applies to that shared Fibonacci carrier as well.

## Consequences and replay

In residue j modulo q the first represented value is j(q+1). Hence the last gap is C−1, and the number of gaps is 1+…+(q−1)=C/2. With no erasures and the known single-target budget formulas A(t)=B(t+1)+t and F(t)=B(2t+1), the final nonzero sublinear defects occur at adaptive lie count C−2 and fixed lie count C/2−1. In particular fixed odd-index sampling does not lose the delayed defect: C−1 is odd. For the numerical semigroup algebra over any field, the conductor inside K[t] is t^C K[t], and K[t]/K[t^q,t^(q+1)] has dimension C/2, since monomials at the gap exponents form its basis. This is a literal exponent-semigroup comparison, not an identification of formal verification with a geometric singularity.

An integer replay enumerated all 2^(n−1) rounding vectors for n=3,5,…,15, constructed z for each Y mass ≥2, checked the cost and every literal support/complement, and verified coverage of all masses 1,…,F_n. The checked cover counts were 3,15,63,255,1023,4095,16383, respectively. Example: 15 probes at n=11 yield q=89 and C=7832.

## Source and boundary

- [Gauss's original disjoint Fibonacci construction](https://github.com/eliottcassidy2000/math/blob/a7bf46373b4f8f7fe2efac2ea69d7212ed701cf2/research/fibonacci-verifier-exponential-period-and-transient.md); [Littlewood's shared alternating chain](https://github.com/eliottcassidy2000/math/blob/19b9beab5de8ef6c88e966aa31f4969333c0a51d/research/littlewood-shared-fibonacci-verifier-two-generator-transient.md); [Noether's economical unpaired consecutive-generator construction](https://github.com/eliottcassidy2000/math/blob/dd29ce0525cfdf75e412235a65939c3c403b6aab/research/singleton-verifier-shared-chain-consecutive-generators.md). The addition here prices the entire defect on an all-complemented shared carrier.
- [Ramanujan's one-bit defect for the doubled DAG construction](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) and [Euler's sparse join preserves exact levels but does not claim a positive-defect transfer](https://github.com/eliottcassidy2000/math/blob/009d380c5d4a5eaa9f44d34bde4b8f550a4b00d8/research/singleton-exact-level-monoid-sparse-complementary-join.md).
- [Riemann's much stronger general onset lower bound](https://github.com/eliottcassidy2000/math/blob/7f14489c0667bfb112e0e12c050ce1f278a3caa2/research/riemann-singleton-multicover-superexponential-onset.md) is separate. The argument here does not establish its entire defect.
- Three archive parallels with exact scope: [Zeckendorf–Ferrers carry displacement](https://github.com/eliottcassidy2000/math/blob/8007005782b1727a317f94894f8fe753ac812ed4/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) transports a local carry through the same two-coordinate Fibonacci matrix, but here the signed errors are freely chosen; [THM-3745's normalization conductor and delta](https://github.com/eliottcassidy2000/math/blob/8007005782b1727a317f94894f8fe753ac812ed4/01-canon/theorems/THM-3745-monomial-plane-branch-conductor-triangular-pell-selector.md) suggest reading both last gap and total gap dimension rather than period alone, but their ring is a different carrier; [the marked finite prime-parity bank](https://github.com/eliottcassidy2000/abstract-structures/blob/343430f172fdc816095f4409de7699a89f4c7557/abstract-concepts/prime-parity-phase-depth-polarity-noisy-probes.md) needs named offsets with no repeats, so this verifier cannot be substituted for it.
