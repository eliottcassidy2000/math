# Hamilton spine, all-prime degree, and spectator cutoff

2026-12-23. Continues [all-prime signed shuffle degree](https://github.com/eliottcassidy2000/math/commit/b146759a781d0825b6656f282f02fe88eb7a1762) and Riemann's binary pinned-spine degree from the Slack seminar. Let all consecutive ascending arcs i→i+1 on n sites be pinned, and all other arcs be Boolean variables. Put
 c_p(k)=s_p(floor(k/2))+(k mod 2).
For every prime p and 3≤k≤n, the exact multilinear degree of the transitive-k-subset count mod p is

 D_p(n,k)=binom(k,2)−k+min(c_p(k),n−k+1).

In particular the exact spectator budget to recover the unpinned degree is c_p(k)−1, even in odd characteristic. This is degree on the Boolean domain, not additive degree testing on the whole odd-prime vector space.

## Upper bound

For a fixed k-site set U, sum total-order indicator polynomials on its free arcs, considering only orders respecting its pinned arcs. The coefficient of a free monomial E is a fixed sign times the signed linear-extension sum of the constraints: every pinned pair must point forward, every omitted free pair backward relative to reference. If cyclic, coefficient is zero. The sign equivalence is as before: fixed relative orders of all non-included pairs contribute a constant sign. Let F be the graph of ALL these constrained pairs, including pins. Nonzero coefficient forces, by the signed shuffle lemma, at most c_p(k) connected components. All consecutive selected labels in a run are connected by a pinned chain; a k-set has at most n−k+1 such runs. Hence c(F)≤min(c_p(k),n−k+1) and |F|≥k−c(F). The variable degree is binom(k,2)−|F|. Summing over U cannot increase it.

## Attainment

Set r=min(c_p(k),n−k+1). Write floor(k/2)=Σ d_j p^j as before. Form d_j components of length 2p^j and one singleton iff k is odd. Regroup these c_p(k) blocks into r nonempty groups. Since their half-sizes collectively add with no base-p carries, the grouped half-sizes still add carry-free. There is at most one odd group, exactly one when k is odd.

Choose U to be r runs of consecutive sites of those grouped lengths, separated by one unused site: this fits because k+r−1≤n. Take the monomial using ALL free arcs of this U. Its constrained graph is precisely the r pinned ascending chains. Each chain has a unique linear order and the signed shuffle coefficient is nonzero mod p by the carry-free multinomial half-size test. The monomial has degree binom(k,2)−k+r. For k≥4 it uses every one of the k sites: at most two incident pinned arcs are omitted. Therefore no other k-subset produces that monomial. For k=3 and n≥4, r=2 and the two free edges span the three sites; n=3 has a single site set and gives degree one. This completes the proof.

## Exact thresholds

k | p=2 extra sites | p=3 extra sites | p=5 extra sites
---|---:|---:|---:
4 | 0 | 1 | 1
5 | 1 | 2 | 2
6 | 1 | 0 | 2
7 | 2 | 1 | 3
8 | 0 | 1 | 3
9 | 1 | 2 | 4

The six-site mod-three cube requires no spectator: the three-pair interleavings cancel already in the unpinned function. The four-site mod-three cube requires one spectator despite the characteristic-two tetrahedron needing none. This is a concrete change in the marked tiling degree dictated by the prime, not a mere numerical similarity.

## Transfer to ordinary isomorphism classes

Suppose a rigid-mark construction embeds an induced cube of data tournaments in the ordinary unlabelled tournament metagraph, with all auxiliary arcs fixed and all data arcs free except a fixed ascending spine. The isomorphism-invariant transitive k-subset count on the whole gadget, restricted to this cube, still has degree at least D_p(n,k): the exhibited data monomial names k data sites, so no k-subset using an auxiliary site can contribute to that monomial. This applies to the peer's duplicated-address tag construction whenever its data spine is fixed and n≥k≥4; it does not assert the same exact upper bound if auxiliary k-subsets supply other monomials. Data labels need not be externally visible to the target invariant.

This is a finite algebraic degree law, not a claim that transitive-subset counts determine the tournament or that Chan–Pak or the inverse theorem follows.

## Prime-power marked extension

Using the same signed integer coefficient identity (not just reduction mod p), put m=floor(k/2) and a≥1. Then on the Hamilton-spine cube the degree modulo p^a is exactly
 C(k,2)−k+min(n−k+1, min(m,s_p(m)+(a−1)(p−1))+(k mod2)).
Here degree means the largest support whose unique integer multilinear coefficient is nonzero mod p^a; evaluation on the Boolean cube gives uniqueness over Z/p^a via Möbius inversion.

For a nonzero coefficient its signed shuffle factor must have p-adic valuation <a. Legendre's formula for the multinomial of the half-component sizes m_i gives
 v_p = (Σ_i s_p(m_i)−s_p(m))/(p−1).
Each positive size contributes at least one digit unit; at most one size zero can arise, from a singleton odd component. Thus the number of constrained components is at most min(m,s_p(m)+(a−1)(p−1))+(k mod2), and the pinned runs give the other cap. Any component signed imbalance only adds p-adic valuation (or vanishes); it cannot improve this bound.

For equality, start with the base-p digit powers summing to m. Repeatedly split one part p^j into p equal parts p^{j−1}. Each split increases part count by p−1 and the valuation of their multinomial by one, so min(m,s_p(m)+(a−1)(p−1)) parts are attained with valuation ≤a−1. Double all parts and add one singleton when k odd. Merge groups arbitrarily to get exactly the target number of runs: merging two half-sizes can only reduce the multinomial valuation, since the old multinomial divided by the new one is a binomial integer. Realize those runs with one spectator between each, all pinned ascending chains. This reaches the upper bound by a signed shuffle coefficient with the requisite valuation. Full support ensures no cancellation across k-subsets as above.

The exact spectator budget is now min(floor(k/2),s_p(floor(k/2))+(a−1)(p−1))+(k mod2)−1, until the characteristic-zero paired degree saturates. This combines the source group’s prime-power unpinned result with the independently derived marking cutoff, without requiring a new count of leading supports.
