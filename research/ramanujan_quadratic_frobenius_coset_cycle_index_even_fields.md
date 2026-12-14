# The quadratic Frobenius coset has a closed cycle census in even characteristic

The [five-phase F₁₆ census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) is the Q=4 case of an elementary classification. Put K=F_(Q²), Q a power of two, G=PGL₂(K), and φ:x↦x^Q. In the following table 1^a means a cycles of length one, and similarly for all other lengths. The final column is the fraction of the coset Gφ.
```
 square type         cycle lengths on P¹(K)                          fraction
 identity            1^(Q+1), 2^((Q²−Q)/2)                            1/[Q(Q²−1)]
 unipotent           1, 4^(Q²/4)                                     1/Q
 split d|Q−1, d>1    1,1, d^((Q−1)/d), (2d)^((Q²−Q)/(2d))            φ_Euler(d)/(2(Q−1))
 swapped d|Q+1,d>1   2, d^((Q+1)/d), (2d)^((Q²−Q−2)/(2d))            φ_Euler(d)/(2(Q+1))
```
At Q=4 these are precisely the four observed shapes and masses. In any Q the fraction-weighted sum of their fixed-subset polynomials gives the number of projective subset classes fixed by φ at each cardinality. This uniform coset statement does not by itself extend the five-phase exception classification.

## Direct square and root calculation

Write s=gφ and h=s²∈G. As s commutes with h, it transports the unordered eigenvalue ratio of h by Q-power. If h were nontrivial nonsplit semisimple over K, its ratio would have order dividing Q²+1 and also Q−1 or Q+1, an impossibility in even characteristic. Hence any nontrivial semisimple h has two K-eigenpoints. Move them to zero and infinity so h:x↦λx. Then s is x↦a x^Q when it preserves the eigenpoints, and x↦a/x^Q when it swaps them. The square multipliers are respectively Norm(a) and a/a^Q. For each specified λ≠1 they give respectively Q+1 or Q−1 roots when λ is in the indicated subgroup. There are Euler φ(d)/2 projective conjugacy classes of h at each order d, and each class has |G|/(Q²−1) members. These yield exactly the two rows of coset fractions in the table.

If h is unipotent, move it to x↦x+1. The commuting s fixes infinity and must be x↦x^Q+b; the square condition is Tr(b)=1, with Q solutions. There is one nontrivial unipotent class of size |G|/Q². The sole h-fixed point is s-fixed, and the remaining cycles have length four.

Every semilinear involution in this coset fixes Q+1 projective points. One elementary descent proof: represent it by Aφ, rescale A by a norm preimage to make its square exactly the identity on K², and write any vector as a K-linear combination of two fixed-space elements via v+sv and b^Qv+bsv, where b+b^Q=1. A fixed-vector basis identifies the action with φ. Thus in the semisimple cases s^d fixes Q+1 points. Away from the two eigenpoints an s-cycle has length d or 2d, since its square has length d. Subtract the fixed eigenpoints of s^d (two or zero) to read each count. The involution fraction is the complement of the three preceding rows.

## First moved size: four already suffices for Q≥8

For four points, normalize three to ∞,0,1, so projective classes are the S₃ cross-ratio orbits on K∖{0,1}. Ordinary averaging gives (Q²+2)/6 classes: identity fixes Q²−2 parameters, the three involutions fix none, the two order-three maps fix two apiece. For the twisted average use identityφ (Q−2 points), an involutionφ represented by x↦1+x^Q (Q trace-one points), and an order-three map composed with φ. Squaring the latter forces an order-three fixed point; its two candidates lie in F₄ and are fixed by φ exactly when Q≡1 mod 3. Write ε=1 in that case and 0 otherwise. The twisted average is (4Q−2+4ε)/6. Hence the number of exchanged pairs of four-point classes is
```
((Q−2)²−4ε)/12.
```
For Q=2 and 4 the number is zero; for Q=8 it is three, and it is positive for every Q≥8. Triple transitivity makes size four the first possible move. In particular the F₁₆ absence at sizes four and five is a small-field phenomenon, not the generic behavior of quadratic Frobenius. The argument compares projective classes and marked coset reads, not canonical arithmetic Frobenius frames.

## Odd Q: same class weights, parity-sensitive cycle lengths

The four families and all **fractions** above remain valid for odd Q; only the cycle lengths change in two cases. Put p=char K. The unipotent row is now
```
1, p^(Q/p), (2p)^((Q²−Q)/(2p)).
```
For split semisimple d even replace its shape by 1,1,(2d)^((Q²−1)/(2d)); for swapped d even use 2,(2d)^((Q²−1)/(2d)). All odd torus orders retain their previous shapes. The identity case is unchanged.

The only possible semisimple square nonsplit even over K would be an involution, by the same eigenvalue-ratio argument. But det(gφ)^2, meaning the determinant of a representative of its square, lies in F_Q^× up to a square, and F_Q^× consists of squares in K. A nonsplit involution over K has trace zero and nonsquare determinant, since −1 is a square in K. So it is excluded. Torus roots and class fractions are as before. For d=2 there is one class for the ratio −1 but the centralizer doubles (both torus and eigenpoint swap), exactly canceling the apparent factor of two in Euler φ(2)/2. Off the eigenpoints, squaring now forces every even-d cycle to have length 2d. In the unipotent case the square is a nonzero translation, so s has order 2p; its p-th power is a quadratic semilinear involution fixing Q+1 points, one of them infinity. This gives the stated p-cycles. Direct enumeration of all 720 and 15,600 transformations for Q=3 and 5, respectively, reproduced these shapes and weights.

For odd Q let r be the number of roots of x²−x+1 in K, and r₀ the number in F_Q. Explicitly r=1 in characteristic 3 and 2 otherwise; r₀=1 in characteristic 3, 2 if Q≡1 mod 3, and 0 otherwise. The four-point exchanged-pair formula becomes
```
(Q²−4Q+3+2(r−r₀))/12.
```
The ordinary cross-ratio average has numerator Q²+1+2r, since each involution now has one fixed parameter. The twisted numerator is 4Q−2+2r₀ by the trace-one and order-three tests. Thus Q=3 has no moved four-point class, Q=5 has exactly one, and all larger odd Q have a move first at size four. This complements the [independent even-field coset derivation](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md).

For Q=3, the ordinary and twisted coefficient averages both give (1,1,1,1,2,2,2,1,1,1,1) across sizes 0…10 (the cycle-index check at sizes 4 and 5 suffices by complement and triple transitivity). Thus quadratic Frobenius moves no classes there, as at Q=2. The delay to size six at Q=4 is exceptional across all fields, and every prime power Q≥5 already has a moved four-class. The [bulk-density asymptotic](https://github.com/eliottcassidy2000/math/blob/af68f9c7324f6631051b28ee7872ac21d4d8adf1/research/ramanujan_projective_frobenius_fixed_classes_bulk_density_asymptotic.md) gives a separate growing-field comparison.
