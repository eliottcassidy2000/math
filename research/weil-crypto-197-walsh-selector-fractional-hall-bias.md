# Exact fractional Hall law for a dependent Walsh selector

**PROVED (finite probability and signed incidence).** Read [crypto-notes 197, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000197-two-source-extractors-negligible-error/README.md). Its discussion distinguishes a selector's marginal distribution from its dependence on the underlying sample. Here we solve an abstract coupling problem for affine Boolean sign menus by exact Hall deficiency. No cryptographic construction or source theorem audit is claimed.

A uniform x∈F2^d carries named signs S_i(x)=(-1)^(a_i·x+b_i), i∈I, with a_i∈F2^d, b_i∈F2. Choose a possibly randomized label J correlated with x, but prescribe its distribution p_i≥0, sum p_i=1. For target sign (-1)^s define the forbidden system for each subset A⊆I:

    a_i·x = 1+s+b_i, i∈A.

Let r(A)=rank{a_i:i∈A}, and c_s(A)=1 if the forbidden system is consistent, 0 otherwise. Then the exact minimum wrong-sign probability over every coupling is

    δ_s=max_(A⊆I) [p(A) − 1 + c_s(A) 2^(−r(A))].

The empty subset gives 0. In particular the maximum positive mean is 1−2δ_0 and the minimum mean is −1+2δ_1.

Proof: define a bipartite good-sign graph with label quota p_i and uniform mass on x. Neighbor union of A is the complement of the simultaneous forbidden equations; its mass is 1−c_s(A)2^(−r(A)). The fractional matching max-flow/min-cut identity gives maximum matched mass 1−δ_s by minimizing source-label capacities outside A plus neighbor capacities. Any maximum matching can be completed to a full joint distribution by arbitrary transport among residual row/column masses, and no such transport can improve good-sign mass (or the matching was not maximum). For rational quotas with denominator dividing 2^d this is also realizable by a deterministic selector on the uniform sample space, by integral matching after scaling. Otherwise rational splitting or randomized couplings are allowed. Intermediate expected means are attainable by mixing couplings.

If the selector observes only a fixed linear quotient π(x) and not the entire x, characters outside the row space of π are balanced conditionally on every observed value. They therefore contribute zero mean independently of the selection rule through that quotient. For visible labels use exactly the same formula restricted to A subsets of visible labels, with the original quotas (not renormalized); augment the matching by a filler label for the invisible mass. With V the sum of visible quotas, max positive signed mean is V−2δ_0, min is −V+2δ_1. This is an exact readout criterion in the fixed linear-observation model.

## All nonzero Walsh labels: a sharp asymmetric triangle

Let all nonzero a in F2^d have b=0 and equal probability 1/(2^d−1), d≥2. Individually every sign is balanced. Nevertheless a uniform label marginal permits a selected sign that is identically positive, while the most negative mean is −1+2^(1−d). Indeed for s=0 the consistent forbidden subsets lie within an affine hyperplane of their span not containing zero, so have at most 2^(r−1) labels. Since 2^(r−1)/(2^d−1)≤1−2^(-r) for 1≤r≤d, δ_0=0. For s=1 every forbidden system is homogeneous and consistent. A rank-r subset contains ≤2^r−1 labels; for r<d its demand does not exceed the neighbor mass. At full set r=d, deficit exactly 2^(-d), which is also the maximum. All x=0 signs are positive, forcing that one unavoidable mass. This symmetric marginal therefore does not make the two target signs symmetric. At d=2 the three nonzero labels form {a,b,a+b}, so attainable means form exactly [−1/2,1]. At d=3 the Fano seven-point menu gives [−3/4,1]. These are exact finite statements about couplings, not an independence approximation.

## Controls and archive

Exact integral maximum-matching versus all Hall subsets: 2000 signed menu cases, d=2..5, 2..7 labels (duplicates and affine shifts allowed), integer quotas summing to 2^d, both target signs. Every case agreed.

* [Cyclic-window adaptive parity](gilbreath-all-circular-window-adaptive-parity-sharp.md): querying an affine quotient does not make unobserved characters determined. Here visibility is precisely its row-space cut, not a count of raw reads.
* [Seven-color Fano/tetrahedral selector atlas](erdos151-seven-color-exact-template-atlas-fano-tetrahedral-repair.md): the rank-three menu's seven labels produce an exact forbidden-system test rather than assuming seven independent outcomes. This is not a #151 selector construction.
* [Metagraph Hall/Bott boundary](../05-knowledge/results/metagraph_hall_bott_20261023/README.md): both use marked capacity instead of pooled marginals; here the max-flow certificate is actually sufficient because the joint space is a fractional transportation polytope.
* Peer [Rule30 prefix WALSH chain law](https://github.com/eliottcassidy2000/math/blob/dbea4b19d5316bf24c59b80bc80f6dc34f96f631/research/littlewood-rule30-component-walsh-marked-chain-law.md): actual conditional signs cannot be replaced by unconditional zero mean on each Walsh direction. Our exact deficit makes the dependence visible even at uniform label marginals.

No conclusion about arbitrary distributions, non-affine selectors, actual prime adjacency, Gilbreath, or absolute shtuka follows.