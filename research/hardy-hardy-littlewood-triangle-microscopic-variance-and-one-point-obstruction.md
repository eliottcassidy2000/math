# Hardy–Littlewood triangle deficit: a microscopic variance criterion and a one-point obstruction

[Neményi's source construction](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) uses a plus event for each twin-prime start and a minus event for each tick of the Hardy–Littlewood reference clock. Let A(X)=#{p≤X:p and p+2 prime}, B(X)=floor(S₂ li₂(X)), where li₂(X)=∫₂ˣ dt/(log t)² and S₂=2∏_(p>2)(1−1/(p−1)²). The optimal triangle deficit is Δ=|A−B|(|A−B|+1)/2 on N=2(A+B)+3 vertices. In particular Δ=o(N²) iff A∼B. The identities below do not prove this asymptotic.

## Exact criterion: the order-X part of microscopic variance

For H=1,2,3 let

    V_H(X) = Σ_(1≤n≤X) (Σ_(0≤j<H)(Λ(n+j)−1))².

Writing Y(n)=Λ(n)−1, expand all three squares. The diagonal terms and lag-one terms cancel (apart from endpoint terms O(log² X)). Only lag two remains:

    V_3(X)−2 V_2(X)+V_1(X) = 2 Σ_(n≤X) Y(n)Y(n+2)+O(log² X).

By the prime number theorem the sum on the right equals Σ Λ(n)Λ(n+2)−X+o(X). Contributions with a proper prime power have size O(√X log³ X); partial summation then gives Σ Λ(n)Λ(n+2)∼S₂ X iff A(X)∼S₂ li₂(X). Thus the exact equivalent estimate is

    V_3(X)−2 V_2(X)+V_1(X) = 2(S₂−1)X+o(X).

This is a microscopic counterpart of the [Montgomery–Soundararajan short-interval variance problem](https://arxiv.org/abs/math/0409258), not the same assertion. Their mesoscopic range is X^δ≤H≤X^(1−δ); the usual leading term of size X log X for fixed H does not resolve this order-X cancellation. The role of the marked lag is analogous to [the marked shift on a tournament character-energy board](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9b4a25afd82936a4f14ce5d96b4ff0e582ee70/research/grh-marked-shift-polarization-individual-character-energy.md): holding the zeroth moment is not the same as preserving the shifted product.

## Obstruction: synthetic tapes with matching GRH-scale one-point counts

There exist sets T₀,T₁ of positive integers with the following properties, simultaneously. For every fixed modulus q and reduced residue a,

    # {n≤X: n∈T_i, n≡a (mod q)} = li(X)/φ(q)+O_q(√X).

Their residue counts even agree *exactly* at common block endpoints, for all q dividing the current wheel once earlier blocks have been excluded. Nevertheless T₀ has no distance-two pairs at all, while T₁ has ≫X/(log X)^(5/4) distance-two pairs for all sufficiently large X. Thus an argument using only one-point progression count estimates, even at square-root accuracy, does not give the target. This does not disprove an implication from the actual Dirichlet GRH plus additional structure of the prime tape.

Construction. In each dyadic slab [Z,2Z) choose W divisible by 6 with W≤(log Z)^(1/4), so that every fixed q eventually divides every later W. For example take W=6 k! with the largest k allowed, starting late enough. Partition the slab into successive blocks of lengths between √Z and 2√Z, allowing integer rounding. If a block runs from b to c, give each reduced W-residue the same integer quota

    m = floor((li(c)−li(Z))/φ(W))−floor((li(b)−li(Z))/φ(W)).

The quota is ≍√Z/(φ(W)log Z). Ignore the first and last two positions of each block. Since W grows slowly, m=o((c−b)/W) uniformly; indeed mW/(c−b)≪W/log Z. For T₀ fill residue classes one at a time. While filling one class, previously chosen points at distance two can forbid at most 2m positions there (one quota each from residues ±2), so more than m permissible positions remain. Same-residue positions are at least W apart. The guards prevent cross-block pairs. For T₁ first select m disjoint pairs (Wt−1,Wt+1) in the block and then fill the remaining reduced residues arbitrarily; both ±1 wheel classes are reduced. This yields at least ≫Z/(φ(W)log Z) pairs in a complete slab. Use the previous complete slab to get the bound at all sufficiently large X.

For any fixed q, after a finite initial segment every W is a multiple of q. Each reduced residue a then has φ(W)/φ(q) lifts. At completed block endpoints the floor errors telescope within each slab, leaving O(φ(W)) error per slab. Summed over dyadic slabs they contribute a power of log X. Inside the last block, both the main term and all points selected there are O(√X). The finite initial segments cost only an O_q(1) term. This proves the stated count estimate. The same phenomenon was seen in a [different ordered-prefix model for Gilbreath](https://github.com/eliottcassidy2000/math/blob/da1df2bbd0b42eb98006a4c84bb2d8557e6f38ca/research/gilbreath-reset-multiset-obstruction-versus-ordered-fold.md): there retaining an unordered budget does not keep the fold order. Neither synthetic obstruction is a counterexample on actual primes.
