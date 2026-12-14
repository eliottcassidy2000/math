# Logarithmic-order transitive tournaments carry arbitrary marked torsion

This improves the [linear-order construction of Hadamard](https://github.com/eliottcassidy2000/math/blob/b9d640f5b8882221303e23eff62e3702ec9d8aea/research/transitive_tournament_every_finite_abelian_gluing_torsion_20261214.md), using the same two-slot integral comparisons and the [cycle-gain Smith model](https://github.com/eliottcassidy2000/math/blob/c4d7cca4d3ffa73076e973fc8e34e36fd6e9f555/research/tournament_colored_overlap_cycle_gain_smith_torsion_20261214.md). Every finite abelian group G occurs as the exact square-zero marked torsion on a transitive tournament of order O(1+log |G|). Conversely any tournament in this comparison model with first-order torsion of order |G| needs at least 1+log₂ |G| vertices. Thus the order scale is sharp, even though the carrier here has exactly one Hamiltonian path. This concerns vertex order, not the number of colors.

## 1. Compile an addition chain into triangles

For a cyclic group of order n≥2, take an addition chain
```
m_0=1, m_1=2, ..., m_L=n+1,   m_k=m_i+m_j with i,j<k.
```
Take the transitive tournament on a root r followed by ordered vertices v_0,...,v_L. Assign a different register color a_k to r→v_k for k<L; assign color a_0 to the final root edge r→v_L. For each chain step give v_i→v_k the color a_j. It is immaterial which of the two summands is i, and doubling uses i=j. The prescribed register edges are distinct because each has a new target. Give every other edge a private color. Here a color a means the two-slot comparison {x_tail,w+a}={x_head,w}, with one common w.

For b=x_r−w, the root edges give x_v−w=b+a_register and b annihilates the register marks by their product relations. The step triangle reads exactly a_k=a_i+a_j until the last step, where it reads a_0=(n+1)a_0. The first doubling edge gives (b+a_0)a_0=0, hence a_0²=0. All subsequent marks are multiples of a_0; any private chord mark can be eliminated as the difference of endpoint marks. After these substitutions every product condition vanishes modulo b a_0=0 and a_0²=0. Conversely, the substitutions reconstruct all coordinates and satisfy precisely the given comparisons. The resulting ring is exactly Z[w,b,a_0]/(n a_0,b a_0,a_0²), so a_0 really has additive order n and the higher-degree conditions do not destroy it.

## 2. Many summands and the exact square-zero ring

For an invariant-factor or cyclic decomposition G=⊕_j Z/n_j, use one common root and one separate chain of registers for each summand. All arcs are forward in any order extending those chains. Give private colors to all unused edges, including edges between chains. The chord between the initial registers of two chains forces a_j a_k=0: the product of its tail offset b+a_j and its increment a_k−a_j, or the reverse version, reduces to that mixed product. Conversely all other inter-chain product conditions vanish once these mixed products do. This gives the exact ring
```
Z[w,b,(a_j)]/(n_j a_j, b a_j, a_j a_k for all j,k).
```
Its torsion is the square-zero module G⊗Z[w], and the first-order mark group at b=a=0 is the same G⊗Z[w].

With binary addition chains the vertex count is
```
1 + Σ_j (⌊log₂(n_j+1)⌋ + popcount(n_j+1)).
```
Indeed a chain for m uses one doubling per binary digit after the leading 1 and one addition of 1 per remaining 1. For n=65,536, the chain for 65,537 uses sixteen doublings and one final addition, hence nineteen vertices instead of 65,538 in the original single-band construction.

## 3. Any first-order realization needs logarithmically many vertices

On a tournament of v vertices, eliminate each color coordinate in the first-order gluing module using one reference edge of that color. The remaining equations equate edge differences. After removing the free common vertex translation, the presentation has at most v−1 columns and each row is the difference of two rows of a directed vertex-edge incidence matrix (its transpose in the usual convention). Quadratic comparisons vanish at first order. Let the presentation have rank r. Every r×r minor is a sum of at most 2^r incidence minors: expand multilinearly in rows, choosing one reference or nonreference incidence row at each choice. Each incidence minor is 0 or ±1 (total unimodularity, also by the elementary forest determinant argument). Hence each original minor has absolute value at most 2^r. The torsion order is the gcd of the nonzero maximal-rank minors, by Smith normal form, and is therefore ≤2^r≤2^(v−1).

This lower bound applies to the order of **first-order** torsion, including the exact square-zero module constructed above. It does not bound a separate higher-degree torsion class that disappears at first order. The comparison model is local and does not produce a global absolute shtuka or an ordinary Chan–Pak selector.
