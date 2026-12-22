# All-lie transition potentials for the adaptive one-bit ordered observer

Generalizes [the one-lie transition-debt lower bound](https://github.com/eliottcassidy2000/math/blob/fbd05041f8d1863b6dcb66666902fb26fa3961a5/research/shannon-gilbreath-binary-adaptive-transition-debt-loglog-lower.md). We allow t arbitrary silent erroneous answers, and each query may be a union of at most b physical intervals (including the special case b=1). Physical rereads are allowed for this lower bound. The actual target is one bit, determined by the color of the hidden single-high site, with 2r cyclic neighboring color transitions.

## Theorem

For any integers m,t,b≥0 with b≥1, and any real numbers A_0,...,A_t, define
[
F_j(s)=\sum_{i=0}^s A_{s-i}{j\choose i}\qquad(0\le s\le t),\quad F_j(-1)=0.
]
If m adaptive queries always decide the binary target under t lies, then
[
r F_m(t)\ le\ b\sum_{j=1}^m2^{m-j}\max_{0\le s\le t}\{0,F_{j-1}(s)-F_{j-1}(s-1)\}.
]
This is an exact family of finite lower bounds, including signed choices of A_i. With t,b fixed and r→∞ it implies
[
m\ \ge\ \log_2(r/b)+t\log_2\log_2 r-\log_2(t!)-o(1).
]
Thus for fixed t,b even computing the binary color of the high slot has the same logarithmic error overhead as finding an unrestricted location, up to an additive constant. For b=1 and repetitions allowed this is sharp in order: compress same-color runs and use the classical comparison search of [Rivest, Meyer, Kleitman, Winklmann and Spencer (1980)](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf), which uses log₂(2r)+t log₂ log₂(2r)+O_t(1) comparisons. With e flagged erasures allowed, a lower bound follows by first forcing e initial queries erased, replacing m by m−e. The general t>1 once-only matching upper bound remains separate; the one-lie case is already proved by the [fresh-boundary endgame](https://github.com/eliottcassidy2000/math/blob/22117c0a9bc7d42af0d42d65f284d4ef27489671/research/shannon-gilbreath-once-only-single-high-fresh-boundary-endgame.md).

## Exact potential proof

For an original adjacent pair of sites with opposite target colors, let a,c be their remaining lie budgets at a decision node, or mark the pair inactive if either budget is negative. Give that pair the potential F_j(min(a,c)) when j queries remain. A terminal correct leaf contains no opposite-color live pair, so its potential sum is zero. Signed potentials are permitted: only conservation and the terminal value are used.

Pascal's identity gives F_j(s)=F_{j-1}(s)+F_{j-1}(s-1). If a query does not separate the pair, its two answer successors have remaining budgets (a,c) and (a−1,c−1), and the sum of successor potentials equals the parent. If the query separates the pair and the budgets are unequal, the two successors' minimum budgets are s and s−1 (including the inactive state at s=0), so again the potential is conserved. Only a separated pair with *equal remaining lie budgets* s can spend potential: its two successors each have minimum s−1, and the drop is F_{j-1}(s)−F_{j-1}(s−1).

Every union of at most b intervals has at most 2b cyclic boundary transitions, so at most 2b of the original physical opposite-color adjacent pairs can be separated by any query, regardless of all previous deletions. At depth m−j the tree has at most 2^(m−j) internal nodes. Sum the potential drops from root to leaves. The root initially has 2r opposite pairs, all with minimum budget t. This is the exact displayed inequality after dividing by two.

No assumption that these adjacent pairs are independent or survive the same transcript is made. Potential is propagated separately along every feasible branch of each pair. This is why a one-bit target can have an error overhead even though there are only two possible outputs.

## Asymptotically sharp choice

Set A_0=1 and A_s=−ell^s for s≥1, ell an integer ≥2. For s≥1,
[
F_{j-1}(s)-F_{j-1}(s-1)\le{j-1\choose s}-(ell+1){j-1\choose s-1}.
]
All omitted coefficient differences are nonpositive. For j≤ell+2 the right hand side is nonpositive (when the upper binomial vanishes this remains true); the s=0 difference is always 1. For j>ell+2 every difference is ≤j^t. Therefore
[
\sum_{j=1}^m2^{-j}\max_s\{0,F_{j-1}(s)-F_{j-1}(s-1)\}
\le1+O_t(ell^t2^{-ell}).
]
Take ell=ceil((t+1)log₂m)+2. For fixed t as m increases,
[
F_m(t)=m^t/t!\,(1-O_t(\log m/m)).
]
Substitution gives the stronger capacity estimate
[
r\le \frac{b\,t!\,2^m}{m^t}(1+O_t(\log m/m)).
]
Taking logarithms (and using m≥log₂(r/b)-O(1)) proves the stated lower bound. For t=0 the clean case is simply the boundary-count argument, with F=1.

This resembles the ordinary Hamming volume bound but applies to the number of **target transitions** rather than number of possible full outputs; it also exposes the distinct roles of the physical interval budget b and the error budget t. No prime adjacency or Gilbreath leading-wall theorem is asserted.
