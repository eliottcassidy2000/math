# The sharp rank-two wild defect in prime degree is the break plus half an edge

The [general different bound](https://github.com/eliottcassidy2000/math/blob/43acaf7ef4d7a0556e62388a64a0a75ef6772d481f8e/research/totally-ramified-phase-zero-rank-and-different-overhead.md) is not sharp in all ramified extensions. For a totally ramified cyclic extension F/K of degree p equal to the residue characteristic, the sharp **rank-two overhead beyond the orbit sum** is
    t + floor(p/2),
where t is the unique lower ramification break, in extension edge units. This is smaller than the different exponent (p−1)(t+1) for p>2. For p=2 it recovers the quadratic value. The geometry of Galois-fixed vertices for quadratic extensions is also discussed in [Casselman's tree notes](https://ncatlab.org/nlab/files/CasselmanOnBruhatTitsTree2014.pdf#page=32).

## One radial jet and its closest actual base vertex

The base rank-two lattice tree sits in the extension tree with each edge subdivided into e=[F:K] edges. Distinguish the convex subdivided subtree from its **actual base vertices**, which occur only at depths 0 mod e. For a rank-two extension lattice vertex at depth ℓ from the standard base vertex, write its radial line jet in an integral chart as (1,z) modulo π^ℓ (swap coordinates over the base if needed). Let
    b = min(ℓ, max_{a∈O_K} v_F(z−a)).
The radial path stays in the subdivided base tree exactly through depth b: a base ray has a base line in this chart, and conversely any integral base line defines such a ray. The closest actual base vertex is one of the two base endpoints bracketing its projection. Therefore its distance to the actual base-vertex set is
    ℓ−b + min(b mod e, e−(b mod e)).
By the same rationalizing-frame argument as in the [unramified distance law](https://github.com/eliottcassidy2000/math/blob/20931bbfc65ee6bd34b29ed4c299f873561b1295/research/marked-projective-board-integral-descent-exact-lattice-distance.md), this equals the minimum primitive determinant exponent of the marked board whose rationalizing lattice is that vertex, once the generic ratios are rational.

## Prime-degree wild fixed tube

Use a uniformizer π and generator σ, with v_F(σπ/π−1)=t≥1. Expand z=Σ_(i=0)^(p−1)c_i π^i with c_i∈O_K. Unless z is already base, its closest base depth is
    b₀=min_(i≥1)(p v_K(c_i)+i).
The valuations for distinct nonzero indices have different residues modulo p, so the least term is unique and subtracting any base element cannot cancel it. For each i=1,…,p−1, binomial expansion and the fact that i is a unit give
    v_F(σ(π^i)−π^i)=i+t.
The same unique least term now gives v_F(σz−z)=b₀+t. Thus the radial jet of depth ℓ is fixed iff ℓ≤b₀+t (or automatically when z is base). A fixed vertex is the same as a stable lattice class; since conjugation preserves determinant valuation, it is also a stable lattice. Its distance to the subdivided base subtree is max(0,ℓ−b₀), so the fixed vertices form exactly the closed t-neighborhood of that subtree.

Every fixed vertex is therefore at distance at most t+floor(p/2) from an actual base vertex. Equality occurs for z=π^a with a=floor(p/2) and ℓ=a+t. This is a stable lattice with no orbit-sum cost, and its distance formula gives equality. For a nonstable input take the stable orbit sum first: in rank two the determinant instability is the additive length of that enlargement at every primitive phase. Thus the same sharp overhead bound holds after the orbit sum.

The two terms have different origins: t measures the branch extending outside the subdivided base geometry, while floor(p/2) is the maximum distance to an allowed base endpoint of one subdivided edge. They generally should not be replaced by the sum of all ramification breaks. Linked archive distinctions: [common cut and named overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [a finite phase versus a persistent branch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [rank versus marked direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This is pointwise local projective descent, not a norm-obstruction result for prescribed permutations or global gluing.
