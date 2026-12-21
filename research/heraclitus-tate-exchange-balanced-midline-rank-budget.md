# Balanced midpoint routing gives an explicit Tate exchange budget

This is a quantitative refinement of the tensor-network lower-bound argument, not an audit of the geometric proof of the Tate conjecture and not a result on Hamilton-count spectra. Source: [Tate divisor proposal, proof sketch](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L270-L306), [block approximation](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L812-L850), [sum and closure](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L1195-L1238), [exchange and error routes](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L1240-L1337). The older [Tate transport replay](https://github.com/eliottcassidy2000/math/commit/6f841ae2700fe1391f0b7739e5e5869e8fc64609) tracks round-trip local charge data; here the question is how much low-rank error the exchange obstruction actually tolerates.

## Result

Take balanced registers A and B of dimension N=2^m, whose entire factors are exchanged. In the paper's tensor model suppose the proposed approximant is a product of a fixed number of block operations and local maps, plus an ordinary rank-R correction. As in the paper, a block has a list of templates, allowed arbitrary multiplicities in a decomposition of A. Let S_i bound the sum of listed block dimensions for layer i (count types once); widths w_i refer to the single moved factor after paper-style padding. Use bounds fixed before Zariski closure. Write

    G = 2 limsup (sum_i sqrt(log_2(w_i)/m))^2.

If G<1 and L=liminf log_2(N^2/R) satisfies

    L > (sqrt(2/(1-G)) + sqrt(2))^2,

then the exchange is outside the closure of the approximants, for all sufficiently large m. Here it suffices to assume S_i=o(N/m); use padding with J_i=ceil(m S_i) and w_i=ceil(N/floor(N/J_i)+S_i), so log w_i differs from log S_i by O(log m). Rank zero can be bounded above by rank one. In particular, widths 2^{o(m)} forbid correction rank fraction <=1/512 for large m; the argument works for every constant fraction strictly below 1/256. These are sufficient obstruction thresholds, not claims of optimality.

## Proof

Use the paper's rectangular tensor value H and its sum-closure penalty 2+epsilon. Let v be the horizontal unit vector and h the vertical vector of length epsilon. Set epsilon^2=gamma/m+gamma^2/(4m^2), so two crossed N-dimensional wires have H=2m+gamma exactly. Put D(x)=sqrt(1+x)-1 and note D(x)<=x/2.

For layer i, with a time interval of length u_i, send its padded width w_i down to the other shore and back, exactly as in the source. The excess cost above the straight register cost for that interval is at most

    u_i log_2(r_i w_i/N) + u_i D(4 epsilon^2/u_i^2) log_2(w_i).

The first sum is o(1) by the whole-copy padding. Minimize the upper bound for the second sum by taking interval lengths proportional to sqrt(log_2(w_i)); Cauchy–Schwarz gives the resulting bound 2 epsilon^2 (sum_i sqrt(log_2(w_i)))^2. Durations may instead be chosen using the fixed a priori width bounds, with a harmless floor to keep zero-cost slots nonzero.

Now route the rank correction, not the product, through the **midline**. Over an initial interval of length alpha, gather both registers at height epsilon/2. Factor the correction through a rank-R wire for time 1-2 alpha, then fan out symmetrically. The exact network excess is

    4 alpha m D(epsilon^2/(4 alpha^2)) - (1-2 alpha) log_2(N^2/R)

and hence at most gamma/(2 alpha) - (1-2 alpha) log_2(N^2/R)+o(1). The midline point is internal, so the external vertex set used by the source's sum-closure lemma is unchanged.

Choose gamma>2/(1-G) close enough to that threshold. The product has excess <= gamma G+o(1)<gamma-2. For the correction to have excess <gamma-2 it suffices to have

    L > gamma/(2 alpha) + 2/(1-2 alpha).

The minimum, over 0<2 alpha<1, is (sqrt(gamma)+sqrt(2))^2. It occurs at 2 alpha=sqrt(gamma)/(sqrt(gamma)+sqrt(2)). Both network bounds, even after the 2+epsilon summation penalty, then lie strictly below the exchange value. The same fixed parameter and size bounds apply before taking closure. The argument uses the paper's tensor-value result, rather than replacing it by classical communication complexity.

## Finite check

For m=1024, gamma=9/4, alpha=1/4, two equal intervals and two padded widths each at most 2^8, suppose each padding inflation is at most 1+2/1024. If rank fraction <=2^-9, epsilon<1/20. The product excess is at most 64 epsilon^2+3/1024<0.145, and the correction excess at most 2m epsilon^2-9/2<0.003. Adding 2+epsilon still gives strictly less than 9/4. These rational upper checks use only D(x)<=x/2 and log_2(1+y)<=y/ln 2.

## Tournament / communication translation

This is an obstruction to exchanging two independent marked registers with fixed typed boundary, robust against ordinary matrix rank errors. It is not an obstruction to computing a single Hamilton-path count: that scalar output can forget most of either register. A transfer would need a family of allowed completions reading out distinguishable marks, and a faithful map from a small tournament compiler to the very same operators and error metric. The repository's [feedback-vertex benchmark](https://github.com/eliottcassidy2000/math/blob/d33831aa30a8306a47051bcbba5065e7ed59f362/05-knowledge/results/session176_tournament_information_20261104/synthesis/NOTE.md) is a useful comparison: two suffix probes recover a prefix even when the streaming recurrence uses only a few arithmetic registers. It is a different, classical, model.
