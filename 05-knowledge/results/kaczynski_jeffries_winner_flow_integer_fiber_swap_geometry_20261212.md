# Jeffries winner decks as integral flows, with exact swap distances

2026-12-12 · Kaczynski

Take [Cinna Davis and OpenAI Codex's Jeffries construction](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) as an input. Its single-group score switch can be transported to the full rank deck, and the winner deck has an exact tournament-tiling quotient. The **integral fiber graph** has closed forms in two cases: for four labels its worst diameter is \(\lfloor M/2\rfloor\) on \(M\) rankings, and for two rankings on any number of labels it is a cube. These are statements about the discrete fiber, not new claims of Jeffries thermodynamic universality or unique dice representations.

## The marked quotient

Let \(w_i(S)\) be player \(i\)'s probability of winning the nonempty group \(S\ni i\) under a random full ranking; this includes independent dice but does not require independence. Orient each ranking as a chain of subsets, adding players from worst to best. For \(B\subseteq V\setminus\{i\}\),
\[
 f_i(B)=\Pr(\text{the exact set below }i\text{ is }B)
       =\sum_{U\supseteq B}(-1)^{|U|-|B|}w_i(U\cup\{i\}).
\]
Thus the complete winner deck is exactly the edge flow on \(B\to B\cup\{i\}\). This is the classical Block–Marschak/Falmagne representation in [Fiorini's flow proof](https://doi.org/10.1016/j.jmp.2003.11.003), not a new characterization of stochastic choice. Its point here is to preserve the *identity* of the predecessors rather than just their number. The corresponding multivariate rank polynomial in a group \(S\) is
\[
 \mathbb E\prod_{j\in S\setminus i}z_j^{1_{\{j<i\}}}
 =\sum_{U\subseteq S\setminus i}w_i(U\cup i)\prod_{j\in U}(z_j-1).
\]
A unit winner correction in \(S_0\) therefore affects only groups containing \(S_0\), in the known coordinate \(\prod_{j\in S_0\setminus i}(z_j-1)\), with its coefficient in probability units. All other marked coordinates remain fixed. This extends the univariate Pascal read used in [Shannon's positional result](https://github.com/eliottcassidy2000/math/commit/b0119dd3476285b190028e76a2e037df5a6f79eb) to the exact set of opponents passed.

At the integer level, any nonnegative conserved edge flow of total value \(M\) decomposes into \(M\) full chains: follow positive flow to the terminal set, subtract one, and iterate. For completeness the normalization equations \(\sum_{i\in S}w_i(S)=1\) imply conservation of the inverted flow, since collecting terms at each intermediate set \(B\) gives the alternating sum over supersets \(S\) of these normalized totals. At an interior set this vanishes; the empty and full sets give unit flux. Thus for rational winner data with common denominator \(M\), all nonnegative Möbius rows suffice for realization by a **uniform list of \(M\) total orders**, but this is not a realization by independent dice. The affine dimension of the unit-flow polytope is \(n2^{n-1}-2^n+1\), from the incidence rank and existence of a strictly positive flow (uniform random permutation).

## Integer swaps and diameter

A swap at an intermediate subset \(B\) exchanges the two suffixes of two full chains passing through \(B\), leaving the edge flow fixed. The real equivalence-by-swaps interpretation is known in [Caradonna and Turansick](https://doi.org/10.1145/3736252.3742551). For multisets of \(M\) rankings the following integer walk gives a quantitative bound without allowing negative multiplicities.

Match the target prefix distribution one rank at a time. At a fixed \(B\) of size \(s\), make a contingency table with rows the order of the \(s\) prefix labels and columns the \(n-s\) possible next labels. The two desired tables have the same row totals by the preceding rank's repair and the same column totals by the fixed edge flow. Their integer difference decomposes into alternating simple cycles. A unit cycle with \(k\) occurrences on each side is repaired by \(k-1\) suffix swaps at \(B\), rotating the corresponding suffix assignments. This never changes earlier prefixes. Since each such cycle consumes \(k\) current units of surplus and \(k\le\min(s!,n-s)\), the cost at \(B\) is at most its flow mass times \(1-1/\min(s!,n-s)\). The total mass at each rank is \(M\); at ranks 0,1 and \(n-1\) no swaps are needed. This proves the global bound
\[
 \operatorname{dist}\ \le\
 M\sum_{s=2}^{n-2}\left(1-\frac1{\min(s!,\,n-s)}\right).
\]

**Four labels, arbitrary \(M\).** Each of the six possible two-label prefix sets \(B\) independently carries a \(2\times2\) integer table: the two possible prefix orders and the two possible suffix orders. Its margins are precisely the incident edge flows. A swap moves the upper-left cell by one, and cannot change any other table. Thus the whole fiber graph is a Cartesian product of paths; its distance is the sum of the absolute differences in the six upper-left cells. The interval width at a node of mass \(M_B\) is at most \(\lfloor M_B/2\rfloor\), by the \(2\times2\) margin formula. The global bound \(\lfloor M/2\rfloor\) is attained by concentrating all paths through one middle set and balancing its two margins. The six elementary square differences also form an integral basis for the linear deck kernel on the 24 permutations, since the six blocks have disjoint supports.

**Two rankings, arbitrary \(n\).** Between consecutive common vertices of the two chains, either they share a single edge or they have two internally disjoint branches. Let \(b\) count the intervals of the latter kind, determined by their edge flow. Any decomposition independently chooses which branch goes to which path in each such interval; label the two paths by the first divergent interval, leaving \(b-1\) free binary choices if \(b>0\). A tail swap toggles all choices after its joining set. In the coordinates given by differences of successive choices it toggles just one bit, and each bit is toggled at a common vertex. Thus the fiber graph is exactly a cube of dimension \(\max(0,b-1)\). Each divergence uses at least two steps, hence the worst diameter is \(\max(0,\lfloor n/2\rfloor-1)\). It is attained by ordering the labels in independent two-label blocks and taking opposite orders within each block. The first nontrivial cube is on four labels; the next coordinate appears on six.

## Exact prescribed winner offsets

There is also an integer form of the external dice construction. For each game \(S\) of size at most \(r\), let \(a_i(S)\) be any integer vector summing to zero. Put \(K=\max(1,\max_S \tfrac12\sum_{i\in S}|a_i(S)|)\). Route each vector as at most \(K\) unit transfers. In the cited Jeffries construction, replace the pair-indexed progression intervals by \(K\) unit-transfer rounds. In a given round each game uses at most one transfer, and different games have distinct polynomial labels \(b_S\); their slot assignments may therefore be chosen independently, even when the donated and receiving players differ across games. Match the progression layout and the signs of the original one-transfer formula. The disjointness and balancing proofs are unchanged. This yields fair dice with \(F=O_r(K n^r)\) faces and
\(W_i(S)=F^{|S|}/|S|+a_i(S)\) in integer win counts. This is not a claim of arbitrary exact probabilities at bounded face count.

Archive draws: the [acyclic subset/Möbius dictionary](https://github.com/eliottcassidy2000/math/commit/a8bfdc14029ad0291a7e758a781bc6032d2363b8) retains marked subsets, the [signed path-reversal code](https://github.com/eliottcassidy2000/math/commit/19443d9b5f048c38fd18d59f194a0269928c3a89) separates path multiplicity from reversal bookkeeping, and the [projective third-moment contact minors](https://github.com/eliottcassidy2000/math/commit/ac1f5901a9d5306a34b6a692721ce5552e1ee7a9) motivate keeping joint factorial data from the full marked predecessor set.
