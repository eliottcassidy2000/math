# The affine-direction moment ladder tends to 4/3

Circular pass 5/223. [Source 000176](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000176-lovasz-schrijver-exponential-length) claims exponential Lovasz–Schrijver proof-length bounds and uses a three-direction moment inequality to make matrix-scaled cell errors relative. Read introduction, model, safe-assignment lemma and three-lines/cell scaling mechanism; surveyed the induction and circuits/limits sections. No Lean build and no claim to reproduce the entire size lower bound.

## Exact generalized inequality
Let U be arrays of independent uniform entries indexed by F_q² and V contain an independent uniform index in each array and its entry. Allow any finite number of independent arrays, and arbitrary nonnegative functions α(U), β(V). Suppose α E[β|U]≤1 and β E[α|V]≤1 almost surely. For any 3≤r≤q+1,
```
E[(αβ)^(4r/(3r+2))] ≤ 1.
```
At r=3 this is exactly the source's 12/11. Using every affine direction gives exponent 4(q+1)/(3q+5), tending to 4/3 as q tends to infinity.

Proof. For each of r distinct directions let Z_i record the line through the sampled point in each array and its entries. Conditional on Z_i, U and V are independent. Conditional on V, all Z_i are independent (their lines intersect only at the given point, and all other entries are independent). Conditional on U, every two Z_i are independent (a pair of transverse affine lines identifies precisely one index). These facts tensor over arrays. Put a_i=E[α|Z_i], b_i=E[β|Z_i]. As in the source, each of
```
A_i=αβ/(a_i b_i), A_0=β^r ∏ a_i, B_ij=α² b_i b_j (i<j)
```
has mean at most one, with 0/0 interpreted as zero. On the positive support,
```
(A_0 ∏ A_i)^(r−1) ∏_{i<j}B_ij = (αβ)^(2r(r−1)).
```
All a_i,b_i cancel. The left has (r−1)(r+1)+r(r−1)/2=(r−1)(3r+2)/2 factors, so arithmetic-geometric mean proves the claimed moment. Zero support causes no difficulty. Thus the source's Hölder exponent for a small event is improved from 1/12 to (r−2)/(4r), approaching 1/4. This improves this particular auxiliary inequality, not the full proof-length exponent (the later constants would have to be reworked).

## Fractional pairing and the structural ceiling
More abstractly, suppose Z_i have the first two independence properties, but only some pairs are conditionally independent given U. If the graph of permitted pairs has nonnegative edge weights w_ij with incident weight sum one at every vertex, use each A_i,A_0 with weight one and B_ij with weight w_ij in the weighted geometric mean. All a_i,b_i cancel as before; total factor weight r+1+r/2 gives the same 4r/(3r+2). A perfect matching suffices on an even bank, and half weight on each edge of an odd cycle suffices on an odd bank. This is a fractional perfect-matching condition, not a requirement that every pair be available. The Petersen graph admits a uniform 1/3 weight on its three incident edges, giving r=10 and exponent 5/4 in any such abstract register. A triangle is the r=3 minimal odd clock.

If instead every t-subset of directions is independent given U while all are independent given V, the same calculation with B_I=α^t∏_{i∈I}b_i and a fractional t-uniform one-factor gives exponent 2r/(r+1+r/t). But in a linear affine geometry with equal-dimensional direction spaces H_i⊂F_q^d, pairwise disjoint nonzero line-content sets (outside their center) require H_i∩H_j=0, hence codimension c≥d/2. Conditional independence of t coset addresses given U requires their quotient map onto the product to be surjective, hence tc≤d. Thus t≤2. This proves 4/3 is the limiting exponent of this particular equal-dimensional affine-direction cancellation method, not an upper bound for all possible moment inequalities.

## Archive bridges
- [collatz-nine-displaced-repair-exact-coordinate-crop.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-nine-displaced-repair-exact-coordinate-crop.md)
- [collatz-mixed-length-slope-one-break-moments.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-mixed-length-slope-one-break-moments.md)
- [conditional-hypergeometric-page-transport.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-hypergeometric-page-transport.md)
The fresh-coordinate Collatz crop charges each actual read rather than counting free masks; the conditional pairing graph likewise charges only allowed overlaps. The unknown-duration moment bank encodes higher moments under a common reference point, mirrored here by the cancellation of all a_i,b_i around the same sampled point. The page-fiber endpoint probe reduction traces a joint many-page event through a fixed pair of endpoints; fractional pairing likewise eliminates the need for full pairwise coverage. These are exact distinctions in their respective models, not a global absolute-shtuka construction or proof of Collatz. The 4/3 limiting value is mathematically derived here, not simply an echo of a previous stretch constant.
