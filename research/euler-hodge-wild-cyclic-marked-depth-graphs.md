# The marked cyclic depths are products except on one congruence class

Extend [the cyclic displacement ladder](shannon-hodge-wild-cyclic-all-depth-galois-displacement.md). Keep its notation: O is the totally ramified cyclic cubic ring of different exponent 4, τ=Tr/3, K=ker τ, δ=ζ₃−1 acts as σ−1 on K, and J=3^eK+3^sZ₃ with 1≤e≤s≤2e. The depth-one log coordinates form 3Z₃ ⊕ K. Knowing their individual scalar and cyclotomic projections does not always specify the simultaneous depth condition.

For log depth i≥2 the exact sublattices inside these coordinates are:
```
i=3k:    I_i = 3^k Z₃ ⊕ 3^k K.
i=3k+1:  I_i = {(3^k a,3^k b) : a+ℓ(b)=0 in F₃}.
i=3k+2:  I_i = 3^(k+1) Z₃ ⊕ 3^k δK.
```
In the middle line k≥1, a∈Z₃, b∈K, and ℓ is the ordinary residue of b in O/πO. It induces an isomorphism K/δK→F₃. This middle line is an actual graph relation between the two previously separated coordinates; it is not a new abstract cyclic factor.

Proof: multiplication by 3^k gives I_(3k+j)=3^k π^jO since 3O=π³O. The ordinary residue on O=Z₃⊕K is (a,b)↦a+ℓ(b). The trace ideal formula gives τ(πO)=Z₃, so there is an element a+b in πO with a a unit. Hence ℓ is nonzero. Since Galois acts trivially on the ordinary residue, δK is in its kernel; their indices are both three. This proves the depth-one ideal relation before scaling. For π²O the trace formula gives τ(π²O)=3Z₃. Subtracting its scalar projection stays inside π²O, since 3Z₃⊂π²O. The remaining K-component has index three in K by the index formula and is Galois stable, hence equals δK.

Modulo J the middle graph survives exactly at 1≤k<e. Indeed the leading residues of both coordinates are then well-defined (s≥e), and all three values of each occur, but only the coupled pairs occur. At k≥e the cyclotomic coordinate is killed; varying the hidden lift of b allows every permitted scalar with no further restriction. In each surviving middle case the image has **index three in the product of its two images**. For fixed cyclotomic address the number of compatible scalars is 3^(s−k−1), versus 3^(s−k) if the two projections were read independently.

Thus for e=3 the hidden scalar relations occur at depths 4 and 7 only; the displacement ladder by itself sees neither of those relations. This is a marked statement about the scaled trace-guard coefficient family, not a geometric cycle-lattice claim.
