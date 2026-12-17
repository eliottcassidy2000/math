# Paley(7): all 21 transitive triangles and the sharp noisy period bank

After the fourteen directed face periods vanish in the [Paley triangular torus](https://github.com/eliottcassidy2000/abstract-structures/commit/484478eaddb43fd1a0fdf49ab794381df6adf7a1), the remaining two winding coordinates take values in an arbitrary nontrivial abelian group A. Read them via **distinct transitive triangles**, with an arbitrary wrong group value counting as one error and with erasures marked. This is a model of noisy *triangle sums*, not faults on individual shared edges or on the fourteen face hypotheses.

For t wrong reports and s erasures set d=2t+s+1. The exact minimum number of fixed transitive triangles that recovers both periods is ceil(3d/2) when d≤14. It is impossible at d≥15 even if all 21 transitive triangles are read. Cleanly there are exactly **147** two-triangle banks, and with one wrong report five triangles suffice and are necessary.

## The three winding types

Use the lattice marking (a,b)↦a+3b mod 7 and the Paley forward differences {1,2,4}. Their lifts are
```
w₁=(1,0), w₂=(−1,1), w₄=(0,−1).
```
Every transitive triangle has a unique source-to-middle-to-sink traversal. Its two forward differences must be equal: distinct elements of {1,2,4} sum outside that set, so in that case the third arc would close a directed face. Therefore each transitive triangle is uniquely (x,x+j,x+2j) with x mod 7 and j in {1,2,4}. Orient it along that traversal and back to the source. Its deck displacement is 2w_j−w_(2j), with 2j interpreted mod 7. The three vectors are
```
λ₁=(3,−1),  λ₂=(−2,3),  λ₄=(−1,−2).
```
They sum to zero, and any two have determinant of absolute value 7. All lie in the index-seven deck lattice, so any two form a full integral basis. They produce seven distinct physical triangles per type, not seven different period values within a type.

## Exact error correction

Orient all reads as above. The period homomorphism gives type values (u,v,−u−v). Every pair (u,v) in A² occurs by the deck construction, and any nonzero difference of triples has at least two nonzero entries. Conversely a nonzero value z in A gives differences (z,−z,0) and its permutations, so even if A has torsion there is no extra hidden constraint. With n₁,n₂,n₄ triangle reads in the three families, the minimum Hamming distance is the sum of the two smallest n_i. This handles the case of zero reads in one family as well. It must be at least d for exact correction: if not, erase at most s differences and split the remaining at most 2t between two candidate reports. If it is, any two candidates consistent with the observed transcript would differ within the erased sites and the at most 2t wrong ones, contradiction.

Summing the three pair constraints n_i+n_j≥d gives at least ceil(3d/2) reads. For d=2k take (k,k,k); for d=2k+1 take (k,k+1,k+1). At optimal total the pair inequalities force exactly those counts up to permutation, and each type contains seven triangles. Hence the counts of optimal unordered banks are binom(7,k)^3 for even d and 3 binom(7,k) binom(7,k+1)^2 for odd d. In particular 3·7²=147 clean banks; one wrong read gives d=3, an optimal bank of size five. The simultaneous good/bad split is cheaper than repeating two fixed period directions independently.

A useful next test is the **shared edge fault** model, in which one physical change corrupts multiple triangle reports and possibly some directed face checks. This fixed-budget theorem does not carry to that model without a new syndrome calculation. It also does not identify the 42 heptagon triangulations with the [42 signed Paley flags](https://github.com/eliottcassidy2000/math/commit/c90123fb7c75ec8fd8d5b587148c28de41e372c6) or provide a geometric absolute shtuka.
