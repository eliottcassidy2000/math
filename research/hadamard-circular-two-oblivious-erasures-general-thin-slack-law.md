# Two oblivious erasures: the whole thin-slack circular sector

Extend the [three-complement law](https://github.com/eliottcassidy2000/math/blob/43eade40a9c5270a7fa3055d900c5bda89a475f3/research/hadamard-a000568-two-oblivious-circle-erasures-three-complement-seam.md) and compare [Euler's wider online two-hole law](https://github.com/eliottcassidy2000/math/blob/cde43f7cc05812883bd03c831c6e2355ced2b5ba/research/euler-circular-two-hole-multicover-mixed-fault.md) and [Cauchy's one-erasure Beatty repair](https://github.com/eliottcassidy2000/math/blob/6dcfd54fdff5064144629b33410f2dd78b34491f/research/cauchy-jordan-uniform-circular-one-erasure-positive-slack-dag.md).

Take n=2m cyclic independent registers and every named width w=m+s window, 1<=s, m>=3s+1. Every register has a singleton rival about one baseline. At most two erased window names are chosen obliviously, before private random coins; erasures announced, no reread, zero error, minimize worst-case expected attempts.

**Theorem.** The exact value is

    2 + [4 + max(4/(m+s-1), 1/(2s))]/(2m).

In particular the kink is m=7s+1 (at n=14s+2). The old three-complement theorem is s=1. The formula here is NOT an assertion for m<=3s, where the complement arc can contain a complementary pair of its own. All algebra is rational.

## Reduction to two successful windows

Put a=m-s, so complement starts relative to x form [x+a,x+w] modulo n, a run of 2s+1 names. Once a successful window is read, randomly order its remaining complements. Against any conditional distribution on at most two failures its expected additional cost is at most 2: with c>=3 remaining candidates and f<=2 failures the mean is (c+1)/(c-f+1), and any already known failures only lower the bound. A noncomplement query necessarily costs at least two further attempts. Hence for any fixed Bayes adversary an optimal deterministic policy can be chosen to read only two successful windows. After a first failure at origin, choose pivot j and then preferred complement k, both nonzero; if j fails, choose any two survivors. If k fails, both faults are spent and one clean complement finishes. First-good branch chooses two distinct complements x,y in order; if both fail any remaining complement finishes. Rotation makes the origin uniform.

The expected cost for a fixed pair of faulty starts at cyclic distance r in [1,m] is

    2 + (4+g_r+b_r)/n.

As in the three-complement argument, g places +1 at dist(x,y), minus one at dist(0,x) (minus two at the antipode), and b counts the distances of j,k from 0 with double weight for antipodal distance. This is simply counting the rotations in which each fault is consumed. The two selected complements have distance <=2s<a; the first complement distance is >=a. The pivot and preferred complement cannot both lie in the distant arc [a,w], because their separation would then be <=2s. If one lies in this arc, the other has distance <=2s from zero: opposite signed positions must have sum in [a,w], or same signed positions must differ by >=a, forcing the claim in either case.

## Lower bounds

Two distributions, each choosing distance then rotating:
- Give distances 1..2s mass 2/(w-1) each, distances 2s+1..a-1 mass 1/(w-1) each, others zero. Total 1. Every g costs 2/(w-1); every b costs at least 2/(w-1), by the preceding dichotomy. Thus correction >=4/(w-1).
- Uniform among distances 1..2s. Every g costs 1/(2s) and b nonnegative. Thus correction >=1/(2s).

These arguments apply to all strategies via the Bayes reduction, not merely strategies promising two successes.

## One explicit rational policy in both regimes

First-good branch: x=a, y=a+d with d uniform in 1..2s. Hence g has mass 1/(2s) at each near distance and -1 at a, no other nonzero entries.

First-bad branch chooses (j,k)=(r,n-b) for the following random distance pairs (r,b), all of which sum to [a,w]. Use independent uniform rotation.

For 3s+1<=m<=7s+1 put L=4/(w-1), f=2sL-1.
- For each r in 1..2s choose pair (r,a) with probability L-1/(2s).
- For each r in 2s+1..a-1 choose pair (r,w-r) with probability L/2. (A pair and its reversed order are distinct choices.)

The total probability is f+(a-1-2s)L/2=1. The middle interval is invariant under r->w-r. Its combined degree contribution is exactly L per distance, even for a midpoint. The near contribution is L-1/(2s); at a it is f<=1, since m>=3s+1. Therefore g+b=L at all r<a and <=0 elsewhere.

For m>=7s+1 choose (r,w-r) uniformly for r in [2s+1,4s]. Both distance sets lie in the middle interval, disjoint because w-4s>=4s+1. Each used middle distance receives 1/(2s), and near distances already receive 1/(2s) from g; distant contribution nonpositive. This attains the second bound.

Zero faults cost 2. With exactly one fault, the rotated first two nominal names hit it with probability 2/n; one extra attempt suffices. Neither is worse than two faults. Thus the policies attain the minimax under the full promise at most two.

## Replay

Exact integer arithmetic using common denominator 2s(w-1) verified 24,435 distance correction values across s=1..12, m=3s+1..max(9s,30). A separate literal query execution (including actual fault names, rotation, both branch choices, no repeat, and complementary success check) verified 3,924,280 policies/fault cases for s<=4 and m<=32. Both branches of the theorem and their shared boundary passed exactly.

At s=2 the kink is n=30, not n=16. The large-circle correction 1/(2s) is a local obstruction from the complement arc's short internal distances, whereas 4/(m+s-1) is a global budget from the whole middle interval. They coincide precisely at its capacity threshold.

## Three fresh archived mechanisms

- [July LRC one-sided AP complement window](https://github.com/eliottcassidy2000/math/commit/b6fe8b091a20e7136004f88cd43726ca0b1faddc) retains a contiguous interval of legal residues. Our surviving complement window is precisely such a named arc, and its difference set is the near-distance lower-bound carrier.
- [Powerful-part signed fractional matching chambers](https://github.com/eliottcassidy2000/math/commit/737901af508a101f27c14403231e00619858d1c7) motivates the degree-balanced repair bank; the near-to-distant and middle-reflection pairs are a literal fractional matching, not merely an aggregate count.
- [June Weyl three-distance residual](https://github.com/eliottcassidy2000/math/commit/bf181923a169ad4591616ceba2fdb8760d8608bd) turns a circular gap bound into a marked forbidden-distance partition. Here the near/middle/distant split has three disjoint carriers exactly until m=3s.

This is a synthetic independent tuple observer, not a theorem on actual prime adjacency or on the unknown Jordan-partition promise. The wide-slack sector and higher oblivious-erasure budgets still need their own laws.
