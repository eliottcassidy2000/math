# Same individual hole risks, different complete-fence fractions

A small exact witness for the [all-order wheel law](euler-gilbreath-fence-all-order-mertens-polynomial.md). Put a single mark at offset 0. Compare hole sets H={2,4} and H'={2,8} in the uniform mark-safe phases modulo the primorial through B. These are chosen subsets of offsets, not the list of all interveners in a prime interval.

At every B all three offsets 2,4,8 have exactly the same individual survival probability: they collide with the mark mod 2, and never collide with it at any odd prime. For B≥3 the two holes in H can never both survive: offsets 0,2,4 fill the residue classes mod 3. For H' the pair survives jointly with exact probability
```
(1/2) product_(5≤p≤B) (p−3)/(p−1).
```
Indeed 2 and 8 coincide mod 3, making two occupied residues with 0. At p≥5 all three offsets are distinct. Inclusion–exclusion shows the complete-fence fraction for H' is strictly larger at every B≥3, by exactly that joint probability. This difference is asymptotic to a positive constant times M_B², where M_B is the exact Mertens product. Neither the individual risks (even as exact functions of B) nor the first-order coefficient can distinguish these fences.

For an arbitrary pair of named holes, an odd prime at which both hit distinct mark-free residues depresses the joint probability compared with independent marginal risks by a factor (D−2)D/(D−1)² with D=p−r_p(A)>1. If they hit the *same* mark-free residue it increases the joint probability by a factor D/(D−1). Thus the second-order term is a signed balance of same-residue and different-residue interactions in the low wheel, followed by a uniform negative interaction at primes above the diameter. The three offsets {2,4,8} isolate this distinction at prime 3 without changing any individual risk. This is an exact CRT witness, not a statement about simultaneous prime patterns.
