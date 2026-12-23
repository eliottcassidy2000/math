# Zero covariance but sharp nonzero dependence in folded tournament Walsh rails
Session 071. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000071-pke-from-sublinear-gap-bdd/README.md) only; independent probability and enumeration. Continues [three-rail Walsh asymptotics](https://github.com/eliottcassidy2000/math/commit/12b5c36791fea6926b2b3eb824d67e263514ceca).

Let U,V be the directional and undirected graph Walsh degrees of a folded self-converse tournament on n=2m+epsilon vertices, distributed according to the normalized multivariate invariant multiplicities, with color degree marginalized. M=binom(m,2). Write P for their joint law, P_U,P_V for marginals, and phi the standard normal density.

**Theorem.** 
E[V|U]=M/2 exactly, consequently Cov(U,V)=0 at every m. Yet
TV(P,P_U⊗P_V) ∼ (64 phi(1)/sqrt(pi)) 2^(−2m−epsilon).
The first signed variance read is
Cov(U,(V−M/2)^2) ∼ −2 m³ 2^(−2m−epsilon).
Thus the hidden dependence survives the vanishing of the entire conditional first moment, not just covariance. Its TV scale is smaller by a factor m than the direction marginal's deviation from a fair binomial, but exponentially larger than the unsigned graph marginal's deviation.

## Exact conditional symmetry
In the joint polynomial from 070, every y-factor (graph orbit) is (1+y^ell). For every permutation term their product is palindromic of degree M, independent of its signed x-factors. Thus for each x-degree u, the graph-degree coefficient sequence is symmetric about M/2. Nonnegativity of invariant multigraded multiplicities gives a true conditional law and proves E[V|U]=M/2. In fact every odd conditional centered graph moment vanishes.

## The leading signed joint correction
Let B denote Bin(M,1/2). Identity contributes B⊗B. A transposition contributes
W D⊗Q, W=binom(m,2)2^(−2m+3−epsilon),
where D is the signed first difference (1−x) times the law of Bin(F,1/2)+2Bin(m−2,1/2), F=binom(m−2,2). It has mass0, first moment −1 and ||D||1∼4/(sqrt(pi)m). Q is the law of Bin(F+1,1/2)+2Bin(m−2,1/2): the unsigned graph rail, with swapped edge fixed and incident edges paired. Its mean is M/2 and its variance exceeds B's by (m−2)/2. Exactly as in the second-difference expansion of 070, using the common Bin(F+1,1/2) and matching first moments, TV(Q,B)∼4 phi(1)/m. The remainder is O(m^(−3/2)): the two residual centered third moments are O(m^(3/2)), and the third difference of the wide binomial has L1 norm O(m^(−3)).

The signed cycle-index remainder beyond transpositions has L1=o(2^(−2m−epsilon)) by the moved-edge mass bound in 070; the estimate decays by an additional exponential in m, so also withstands any fixed polynomial moments. The normalization differs negligibly from identity. Thus
P=B⊗B+W D⊗Q+remainder,
P_U=B+W D+remainder, P_V=B+remainder.
Subtract product to obtain W D⊗(Q−B)+remainder. Tensor L1 factors exactly. Since W∼4m²2^(−2m−epsilon), the TV is
W ||D||1 TV(Q,B) ∼(64 phi(1)/sqrt(pi))2^(−2m−epsilon).
This proves a sharp dependence invisible to both the exact conditional first-moment register and the far smaller unsigned marginal correction.

For the mixed signed variance covariance, the identity contribution vanishes and the transposition gives W · first-moment(D) · [Var(Q)−Var(B)] after product subtraction, i.e. −W(m−2)/2∼−2m³2^(−2m−epsilon). The exponentially smaller remainder does not affect this polynomial moment.

## Archive connection
This is a direct structural analogue of the peer's shared-prime coupling and entropy-transport distinction between independent marginals and a named joint read. Earlier [folded binary matrices](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md), [all-order defect hierarchy](https://github.com/eliottcassidy2000/math/commit/03895ec64cb5a1fb2cff12f16dfa4815edc22f73), and [Euler's central bit gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md) make the separate rails explicit. The new joint dependence is a concrete quadratic read revealing a named symmetry even when all linear cross moments are blind. It concerns the weighted folded spectrum, not ordinary unlabeled-tournament sampling.
