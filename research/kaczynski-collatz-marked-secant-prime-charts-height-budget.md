# Named affine secants: exact prime-chart separation and a marked height budget

2026-12-23. A generic certificate interface joining [the 61/29 weighted handoff chart](https://github.com/eliottcassidy2000/math/commit/b06301840d6535da41d152be0a3c6e4cf2ee2afd), the [Zero-Regiment exact handoff](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentBoundaryHandoff.lean), and [Shannon's dense actual-orbit merge compiler](https://github.com/eliottcassidy2000/math/commit/c55e1dd241dbd0fbadb10d6ce9675579181c9b6e). A dense refinement can force collision or force separation depending on the target; neither changes an already fixed seed without accounting for its new height.

## Complete directed-pair chart

Fix a genuine finite odd-step valuation word with total K odd steps and S halvings, and mark r+1 distinct time indices 0=k_0<...<k_r=K (e.g. all handoff boundaries). The affine prefix maps have the same rational input x and can all be expressed in the SAME denominator frame:

    F_i(x)=(a_i x+b_i)/2^S,
    a_i=3^k_i 2^(S−S_i).

The slopes a_i are pairwise distinct by unique prime factorization. Let p be odd and not divide the nonzero integer

    G=product_(i<j)|a_i−a_j|.

For every pair (i,j) a modular collision occurs at exactly one starting label

    r_ij=(b_j−b_i)/(a_i−a_j) mod p.

Consequently the exact number of source residues with all r+1 endpoints distinct is

    p − |{r_ij : i<j}|.

This is the secant-direction set of points (a_i,b_i) in one marked plane, with each complete-graph edge carrying one actual forbidden residue; repeated direction labels reduce, not increase, the cost. It is not necessary to inspect the endpoint heights. At p>binom(r+1,2) there is at least one such residue, and the displayed formula determines all of them. For composite odd M the same edge gives the exact linear congruence: solve iff gcd(a_i−a_j,M) divides b_j−b_i, then it excludes precisely one residue class modulo M/gcd(a_i−a_j,M).

## Refinement with a polynomial height budget

Suppose the given valuation word starts on a compatible residue cylinder of modulus 2^(S+1), and preserve an arbitrary existing odd modulus L and its marked residue. Choose a new prime p>binom(r+1,2) not dividing LG. By CRT every safe p-residue produces a compatible refinement of modulus 2^(S+1)Lp. Thus the least positive lift costs at most this modulus; the exact density within the old cylinder is the fraction p−|{r_ij}| over p.

To make the choice effective, take the first prime above the pair-count that does not divide LG. It is enough to search until the product of candidate primes exceeds LG, since otherwise every candidate could divide it. The standard Chebyshev bounds on the logarithmic prime product give a sufficient search ceiling of
```
p=O(log L + (r+1)^2 (K+S+1)).
```
Indeed log G<=binom(r+1,2)(K log3+S log2). This is a polynomial-sized odd chart and an explicit multiplicative height cost on the SAME initial coordinate. It proves existence of separated refinements, not separation of every fixed n.

## Fixed seed: an equivalence, without changing its address

For a given legal positive seed n, compute instead the marked integer product

    V=product_(i<j)|a_i n+b_i−a_j n−b_j|.

If an actual endpoint collision occurs then V=0 and no odd modulus can distinguish all endpoints. Conversely if V≠0, every prime p not dividing V distinguishes them, directly by the congruence of the SAME affine numerator frame (2 is invertible). This yields an exact equivalence: endpoint injectivity iff some odd prime read distinguishes all endpoints.

Since every accelerated odd step T(u)<=2u, all actual sampled heights are <=2^K n. Each marked numerator difference is bounded by 2^(S+K)n. Therefore one can choose p with

    p=O(log L + (r+1)^2(S+K+log(n+1))).

Operationally, a candidate prime is checked using just n mod p and the marked affine and halving word mod p; there is no need to compute or store the large endpoints or V itself. The bound on V is a proof that the search will succeed if the endpoints are actually distinct. The source n is never changed. This supplies precisely the missing collision-free subcertificate in a weighted-height descent proof. It is not a proof that any particular orbit is collision-free, since then V may vanish. If every candidate within the proved ceiling fails, that certifies actual endpoint equality for some marked pair (under the genuine guards).

The 27 handoff example used p=61 because it is the first odd modulus separating those actual 16 endpoint residues; the generic construction is intentionally an upper bound, not an assertion this modulus always works.

## Three archive bridges
- [Lonely Runner residual as a round-tournament event](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-lrc-residual-is-a-round-tournament-event.md): relational comparisons live in named difference directions, not just point counts. Here the forbidden source labels are literally marked secant slopes.
- [Collatz Pell one-lie distinct-prime budget](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-pell-37643-digit-one-lie-distinct-prime-budget.md): reflections in an odd-prime chart are exact alias relations, and a separate mark distinguishes them. Here all pair aliases on one prime chart are enumerated by an explicit linear formula.
- [Harmonic Fermat norm transport and exact marked height](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/harmonic_fermat_norm_transport_and_exact_marked_height_20261210.md): the same integer comparison carries its full local defect and the size bound. The product V and the read modulo p use the same affine numerator frame and give a marked height bound without pretending residue equality were integer equality.

Global Collatz still requires a uniform genuine weighted-surplus certificate, or a collision-exclusion argument in precisely the relevant segments.
