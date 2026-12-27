# Counterexample-side Kraft inequality on distinct actual Collatz addresses

2026-12-27. Combine the [physical cheap-window scarcity theorem](https://github.com/eliottcassidy2000/each-problem/commit/526810f51254882e8aa7b8edf39e83c43d2b54f5) and the [adaptive 0.30 entropy and mechanical-context theorem](https://github.com/eliottcassidy2000/math/commit/5bfd6f6d1dd45b491030e894547c2cc22b5ded3f). The new result is an average information lower bound on a hypothetical failing trajectory, including adaptive observer selection; not merely the number of windows below a fixed threshold. No entropy or tariff assumption on that failing trajectory is made.

## Physical distinctness receipt

Use the same actual signed first-crossing envelope with strictly increasing i_j=b_j+d_j, b_j=max(j,floor(beta*j-a)), beta=log2 3 and d_j in {-1,0,+1}, j<=i_j<=floor(beta*j). Suppose x>1 fails to descend at its first coefficient crossing. Put y=log2 x, L=ceil(log2(64(x+1))), n=ceil(.631(L+2))+1 and A=1/5.27. The [pinned effective-log lemma](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) gives r>X0=(x/2^70)^A and no positive cycle of period <=X0 with minimum>=x. All physical starts t<X0 are distinct under failure: before crossing the states are >=x, and the signed-strip bound gives T^t(x)<16(x+t)<32x<2^L. A repeated state creates precisely the excluded short positive cycle. No probabilistic assumption is involved.

Take R=floor(X0/(2 beta)) consecutive rank starts j=P+6,...,P+R+5, with P=O(log x) a bound on requested mechanical context length. For sufficiently large x, i_j<X0, all n necessary ranks lie before r, and every start has sufficient past nonclamped gaps. Use the L-bit parity factor starting at the ACTUAL odd position i_j. These R factors are different because parity factors of length L determine residue modulo 2^L, and the corresponding positive states below 2^L are different.

The trace and n consecutive signed labels determine the entire physical factor, WITHOUT an extra two-valued offset: use relative odd positions b_(j+h)-b_j+d_(j+h)-d_j. For h=n the latter is >= beta n-3>L by the definition of n; all physical marks inside the window therefore occur among the n actual ranks. The first odd mark is position zero. There are at most n+p+1 mechanical phase patterns when also naming p-1 preceding gaps.

## A direct Kraft bound, all entropy levels at once

For each depth p let E_p(j)=(n-1)h_p(j) be the empirical entropy total of that window, conditioning on the previous sign and the preceding p-1 gaps plus current gap. Let the observed row lengths be N_r and legal destination counts d_r in {1,2,3}. Define

    B_p(j)= sum_{d_r=2} .5 log2(4N_r+1)
             + sum_{d_r=3} log2(2N_r+1),
    C_p(j)= E_p(j)+ B_p(j)+log2(3(n+p+1)).

The independently normalized Dirichlet-half queues of the cited proof assign probability at least 2^(-E_p-B_p) to this word given its initial sign and mechanical trace. The initial sign is chosen uniformly among 3, and the trace among at most n+p+1 possibilities, giving a subprobability on literal descriptions of mass at least 2^(-C_p). Any two different physical parity factors cannot have the same description (the decoder is deterministic). Choose one description for each of the R distinct factors. It follows that

    sum_{j=1}^R 2^(-C_p(j)) <= 1.

Now allow any fixed menu p=1,...,P selected separately at each actual window. Give each decoder mass 1/P (for P=1 no tag overhead) and define its penalized envelope

    C_*(j)= min_{p<=P} C_p(j) + log2 P.

Choose the minimizing decoder for each physical factor, so again sum_j 2^(-C_*(j)) <=1. One can add any finite family of other deterministic prefix decoders, including the ten-mode language bank with a uniform code over its verified finite set, using any positive mixture masses summing to one. The result uses actual description mass; it never presumes independent windows or conditions. In particular Jensen and the elementary counting consequence give

    (1/R) sum C_*(j) >= log2 R = A y - O(1),
    #{j:C_*(j)<=log2 R - b}/R <= 2^(-b)  for b>=0.

This is an exact exponentially decaying deficit tail in BITS and an optimized average lower bound, not merely one expensive patch. It remains valid when the selected receiver depends on the entire observed window.

## First-order rate and global register

For p=1, the explicit tighter AM--GM from the queue theorem gives B_1<=4 log2(n+1)-4. There are at most n phase cells for the n-rank trace; safely use n+1. Thus

    sum_{j=1}^R 2^(-(n-1)h_1(j)) <= 3(n+1)^5/16.

Consequently for any real h>=0,

    #{j:h_1(j)<=h}/R <= [3(n+1)^5/(16R)] 2^(h(n-1)),
    mean_j h_1(j) >= [log2 R -5 log2(n+1)-log2(3/16)]/(n-1).

For n=.631 y+O(1), define hcrit=A/.631=1/(5.27*.631). As x increases, for every fixed delta>0 almost every window has h_1>hcrit-delta with exceptional fraction O(y^5 x^(-.631 delta)), and the mean has lower bound hcrit-O(log y/y). The same argument quantifies the near-critical moving threshold hcrit-c log2 y/y; taking c>5/.631 makes the exceptional fraction vanish. This improves the fixed .29 and .30 statements to an entire explicit quantile curve.

There is also a genuine whole-prefix empirical entropy lower bound, not just a mean over short windows. Let G be the aggregate first-order transition count table on the union of R overlapping n-rank windows, of length R+n-1. The entropy functional E on nonnegative row counts is homogeneous and concave, hence superadditive; it is also coordinatewise nondecreasing (its partial derivatives are log(row total/entry)>=0, with continuity at zero). Every transition contributes to at most n-1 windows. Thus

    (n-1) sum_j h_1(j)=sum_j E(N_j)
          <= E(sum_j N_j) <= (n-1) E(G).

Dividing by (n-1)(R+n-2), the actual aggregate conditional entropy h_G is >=R/(R+n-2) times the local mean. In particular the GLOBAL named transition register obeys h_G>=hcrit-O(log y/y). The first-order normalized empirical entropy near the rate boundary is therefore a necessary counterexample condition both locally and across the actual named prefix.

## Growing contextual observers

For each p the trace admits only p+1 length-p gap patterns, so B_p<=3(p+1) log2(2n+1). For adaptive p<=P the Kraft envelope implies the same mean lower bound with *each actual observed queue penalty*, rather than a worst-case cost on the context depth. If P<=L/(1000 log2(L+2)), then even the crude uniform overhead is <=.0032 L+O(log L), so an adaptive choice with h_p<=h costs at most .631 h y+.0032 y+O(log y), and its fraction in the distinct physical start bank is O(y^c x^(-[A-.631h-.0032])) for a fixed c from the naming overhead. For h=.29 the exponent is still positive. This is a simultaneous necessary condition for all eligible moving mechanical observers, not merely a statement about a fixed p (and not a claim about unknown past labels, whose context count is different).

## Structural links and boundary

The [mechanical context card](https://github.com/eliottcassidy2000/abstract-structures/commit/e16e8719ecee2014bc4d0885d79f2f1b13b6d02b) and the [adaptive Erdős #25 unit information archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_adaptive_unit_information_erdos_20261210.md) motivate paying for the selected decoder, while the [whole-prefix scarcity theorem](https://github.com/eliottcassidy2000/each-problem/commit/526810f51254882e8aa7b8edf39e83c43d2b54f5) supplies the literal distinct addresses. The transition-table functional is superadditive but the physical windows are highly overlapping: no stochastic entropy-equipartition assumption is valid. The necessary information rate is an obstruction for low-complexity symbolic models of a failing orbit; it does NOT prove that all actual signed words have low entropy, or that unrestricted Collatz holds.
