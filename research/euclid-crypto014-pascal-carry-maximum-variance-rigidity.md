# Sharp carry variance and rigidity of nearly extremal digit rows (rotation 40/223)
Source inspiration [000014 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000014-standards), abstract clause-level distinction of an exact stopping coefficient from its sampled value. Standalone number theory: waiting for k successful independent Bernoulli events has f-failure coefficient C(k+f−1,k−1). We study its Pascal valuation, not any security implementation.

For p prime let K be fixed with D base-p digits, and F uniform in [0,p^T), then T→∞. V=v_p(C(K+F,K)) tends in distribution and moments to total carries in addition of K and independent uniform p-adic digits; factorial valuation telescopes by digit sums. Define π_i=(K mod p^i)/p^i, i≥1; carry indicator C_i has mean π_i. The conditional expectation difference from previous state is 1/p, so for i≤j Cov(C_i,C_j)=p^(i−j)π_i(1−π_i). Consequently
 E V=s_p(K)/(p−1);
 Var V=(p+1)/(p−1)·Σ_(i≥1)π_i(1−π_i).
Beyond D, π_i=π_D p^(D−i), so tail sum is exactly π_D/(p−1)−π_D²/(p²−1). The limit is justified by the geometric decay of further carries after the final nonzero digit, giving uniform moment bounds for that tail.

## Binary exact maximum-defect identity
Write y_i=π_i−1/2, y_0=−1/2. If bit b_i∈{0,1}, 2y_i−y_(i−1)=b_i−1/2, so square gives
 1/4=6y_i²+3y_(i−1)²−2(y_i+y_(i−1))².
Summing exactly,
 Σ_(i=1)^D π_i(1−π_i)=2D/9+(y_0²−y_D²)/3−(2/9)Σ_(i=1)^D(y_i+y_(i−1))².
Thus Var V≤2D/3+O(1), and alternating bits attain equality to O(1). This proves the sharp coefficient, not merely a trial alternating sequence. More strongly, a family is near-maximal (Var V=2D/3−o(D), allowing O(1) positive error) iff the number of adjacent equal bits is o(D). Indeed consecutive ones force y_i≥1/4 and y_(i−1)≥0; consecutive zeros give symmetric inequality. Every such adjacency contributes at least 1/16 to defect sum. Conversely on any alternating run, y_i approaches the alternating ±1/6 orbit geometrically; accumulated defect per run O(1). This is a full rigidity theorem at leading order. The old finite Pascal-row borrow clock has the analogous sharp coefficient/rigidity by its uniform O(1) boundary correction ([proof of that correction](https://github.com/eliottcassidy2000/math/blob/bd44e6fb3a368dfe154af8e58809a98e82a4630e/research/heraclitus-pascal-fixed-row-exact-covariance-digit-gaussian.md)); its complement digits merely reverse signs.

For K=2^s−1: mean=s, exact variance=4(1−2^(−s)) (sum π_i=1−2^−i through i=s and geometric tail). Hence a power-of-two success target k=2^s has bounded variance of the binomial valuation despite growing depth, as opposed to worst alternating rows. This is about uniform failure-index sampling, not the actual geometric distribution of waiting times.

## Odd prime contrast
Trivial π_i(1−π_i)≤1/4 is sharp in leading order by repeatedly taking midpoint digit (p−1)/2. Thus maximal asymptotic variance coefficient (p+1)/[4(p−1)]. A sequence achieves this to o(D) iff all but o(D) digits equal the midpoint: non-midpoint digits force |y_i|≥1/(2p) since previous |y|≤1/2; midpoint runs contract by factor p and contribute O(1) defect per exceptional run. Binary optimal phase alternates; odd bases can stay at a single fixed point. Pythagorean comparison is formal dynamical geometry, not a claimed prime theorem.

Exact check: 32766 binary words through length14 satisfy identity; finite maximum search through D16 produced two endpoint-modified alternating candidates beyond D3 (not claimed as a proved exact finite optimizer):
[{"D":1,"max":2,"best":["1"]},{"D":2,"max":3,"best":["11"]},{"D":3,"max":3.5,"best":["101","111"]},{"D":4,"max":4.25,"best":["1011","1101"]},{"D":5,"max":4.875,"best":["10101","11011"]},{"D":6,"max":5.5625,"best":["101011","110101"]},{"D":7,"max":6.21875,"best":["1010101","1101011"]},{"D":8,"max":6.890625,"best":["10101011","11010101"]},{"D":9,"max":7.5546875,"best":["101010101","110101011"]},{"D":10,"max":8.22265625,"best":["1010101011","1101010101"]},{"D":11,"max":8.888671875,"best":["10101010101","11010101011"]},{"D":12,"max":9.5556640625,"best":["101010101011","110101010101"]},{"D":13,"max":10.22216796875,"best":["1010101010101","1101010101011"]},{"D":14,"max":10.888916015625,"best":["10101010101011","11010101010101"]},{"D":15,"max":11.5555419921875,"best":["101010101010101","110101010101011"]},{"D":16,"max":12.22222900390625,"best":["1010101010101011","1101010101010101"]}]

Three archive roots:
[Fixed-row carry critical residue profile](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-fixed-row-carry-residue-critical-profile.md): variance scale enters exact modular mixing; we now optimize and classify that scale.
[Clipped Pascal swap carry-free lifetime](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clipped-pascal-swap-carry-free-lifetime.md): a different named bit-level cutoff.
[Half-time Kummer 27 and127 tap budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-time-carry-kummer-tap-budget.md): valuation vs observed parity, not actual prime adjacency.
Peer [dyadic vote transpose](https://app.slack.com/archives/C0CR5PHT4LR/p1797997538845229) retains actual digit weights; the variance defect here explicitly charges deviations from a phase orbit.
