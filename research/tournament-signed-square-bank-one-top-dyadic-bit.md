# Signed square reads miss one top dyadic bit, not one per layer

The [binary odd/even cycle polygon](https://github.com/eliottcassidy2000/math/blob/91602d899f6b6e8c202ab6a1be362b2d6fe61415/research/tournament-cycle-parity-odd-even-entropy-polygon.md) leaves global reversal invisible to the even bank. The integral lift of the **full signed four-cycle bank** makes that ambiguity more precise. It is a single top 2-torsion bit at every even modulus, and it disappears at every odd modulus. It is not lost independently at each dyadic layer.

Fix n>=4 and orient each edge of K_n once as reference. The integral cycle lattice has basis t_ij given by the oriented triangles through a common root, one for each edge on the remaining n−1 points. Its rank is R=binom(n−1,2). For an arbitrary edge label vector over Z/q, write y_ij for its pairing with t_ij. Every vector y can occur: set the root-edge labels to zero. The measurements here are signed cycle sums of these labels, not orientation statistics at q>2.

For i<j<k, the three different signed squares on root,i,j,k give, up to overall choices of sign,
```
t_ij + t_jk,     t_ik − t_jk,     t_ij − t_ik.
```
Their coefficient determinant in (t_ij,t_ik,t_jk) is −2. In the kernel of the square measurements the three y entries are equal and twice their common value is zero. Every pair of nonroot edges in a common triangle is therefore tied together. Those ties connect all nonroot edges, by the line graph of the complete graph on n−1 points. Consequently the kernel of the full square read on the triangle coordinates is exactly
```
{ (z,z,...,z) : 2z=0 in Z/q }.
```
For sufficiency, a vector of this form vanishes on every square: each square has even total coefficient sum in the triangle basis modulo two (equivalently a sum of binary triangle cycles represents its four edges). This includes squares not passing through the root.

Thus the full signed-square image has q^R/gcd(2,q) points. Equivalently its integral Smith factors relative to the saturated cycle lattice are 1 with multiplicity R−1 and one 2: the rooted triples above put every 2t_ij in the square lattice, and its mod-two image is the even-weight hyperplane of the triangle basis. At q=2^h, the information size for a uniform edge vector is precisely hR−1 bits, whereas copying the mod-two rank h times gives h(R−1) and misses h−1 bits. At odd q the square image is already injective on all switching-cycle coordinates.

**Mixed-depth comparison.** Read all signed squares modulo p^b and all triangles modulo p^a, starting from uniformly random higher-precision edge labels. If a>=b the total contribution is aR p-digits. For a<b the squares alone suffice for all the listed lower triangle digits: their only ambiguity at p=2 is the common translation by 2^(b−1), and it reduces to zero mod 2^a. The joint contribution is then bR at odd p and bR−1 at p=2. If needed, one triangle at depth b resolves the entire residual ambiguity (exactly one effective bit conditional on the squares). At depth b−1 no choice of further triangle marks can resolve it.

This is distinct from the [projective-plane selected-face obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c92d9f166070d6f636ad9dd0ba3f3b5fd1bc9520/abstract-concepts/tournament-triangle-readouts-first-dyadic-torsion.md): here the complete bank of four-cycles has a known single global bit, already on four vertices. It supplies an exact toy congruence fiber for the divided-seam information calculation; it does not identify the released Witt frame.
