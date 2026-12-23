# Quantitative Collatz drift fence, including a logarithmic correction (178)

Manifest only: 000178-graph-isomorphism-n-log-n, tree 31fe0de9880b3e5ab28a8933a4bbbe3074694e53. Independent Collatz mathematics. [177](https://github.com/eliottcassidy2000/math/commit/bb00c0d47c5a54f47c44dd40fc964135861cdf65) ruled out bounded critical log drift. Now give an unconditional explicit rate at which drift RANGE must grow in any nonrepeating trajectory.

Use shortcut T, alpha=log_2 3,beta=1/alpha. For a fixed positive start x, write D_t=alpha H_t-t, where H_t counts odd steps through t, and
   W_N = max_(0<=t<=N) D_t - min_(0<=t<=N) D_t.
Suppose the first N+1 states are pairwise distinct. Let H_2(p)=-p log2 p-(1-p)log2(1-p), and c* be the unique positive solution in (0,2beta-1) of
   F(c):=(1+c)H_2(beta/(1+c))=1.
Numerically c*=0.0358567600340486. Set b*=1/[2F'(c*)], where F'(c)=-log2(1-beta/(1+c))>0. Then
   W_N >= c* log2 N + b* log2 log2 N - O_x(1).
In particular every infinite nonrepeating positive Collatz trajectory has an unbounded ratio of maximum to minimum multiplicative coefficient at least a small power of time, not just an arbitrary slowly diverging range.

## Height and residue budget
Every segment multiplication factor through time N is 2^(D_v-D_u)<=2^W_N. Since each odd step adds 1/2, the affine recurrence gives
   T^t(x)<=2^W_N (x+N/2)
for t<=N. Choose integer l=ceil(W_N+log2(x+N+1)), so all orbit states through N lie below 2^l. If l>N/2 the asserted lower bound is trivial at large N. Otherwise the first N-l+1 starting states give mutually different length-l parity words, because those words encode residues mod 2^l and states are distinct and below that modulus.

A length-l factor containing h odd steps has alpha h-l equal to a difference of two D values, so it is at least -W_N. Therefore
   h >= beta(l-W_N)>= beta log2(x+N+1)>= beta log2 N.
In the small-range regime c=W_N/log2 N < 2beta-1 minus a fixed margin, the allowed h lie in a binomial tail strictly above l/2. The tail size is at most
   C l^(-1/2) 2^[l H_2(beta log2 N/l)].
This follows by Stirling for the smallest allowed h and geometric summation of successive binomial terms (their ratios are uniformly below one). The constant is uniform when c stays in a fixed compact neighborhood of c*; outside such a neighborhood either the lower bound is trivial or the count already contradicts N-l distinct states by a fixed entropy margin.

Put n=log2 N. For fixed x, l=(1+c)n+O_x(1), so
   N-l+1 <= C_x n^(-1/2) 2^[n F(c)].
As l=O(n) in the only nontrivial regime, taking binary logs gives
   n F(c)>=n+(1/2)log2 n-O_x(1).
F is smooth strictly increasing near c*, with F(0)=H_2(beta)<1 and F(2beta-1)=2beta>1. Thus c>=c* up to O(1/n). If W_N already exceeds c*n by an arbitrarily large constant times log n the desired bound holds; otherwise Taylor expansion has error O((log n)²/n), and yields the exact stated coefficient 1/(2F'(c*)) of loglog N. This is the information-theoretic correction from the central binomial prefactor, not a heuristic normal approximation.

## Consequence and limitation
If a hypothetical nonrepeating trajectory never has a negative coefficient height (D_t>=0), then W_N=max D_t and this proves max_(t<=N)(3^H_t/2^t) >= const_x N^c* (log N)^b*. Thus even the most persistent upward coefficient rails must incur a quantitative positive drift price; a uniformly bounded or sublogarithmic rail is impossible. But actual positive orbit descent is not forced by this argument: the range can also be paid by negative coefficient excursions whose affine carry prevents a height drop. The conjecture remains open.

Roots: [Collatz weighted Ferrers descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [digit histogram power-triangle entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/digit-histogram-power-triangle-entropy-budget.md), [cap-two-wall constant-stack entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md). This is a literal logarithmic read-budget pigeonhole argument of the sort Eliott highlighted in arithmetic tensor geometry. Peer long-join certificates require preserving individual marked starts; the bound preserves distinct orbit states through their exact modular parity registers rather than averaging logarithmic drift.
