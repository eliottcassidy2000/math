# Mixed traces align the hidden scale of a tied tournament seam

The [tied Pfaffian seam](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) reads a characteristic polynomial for each registered matching. The [binary fiber classification](https://github.com/eliottcassidy2000/math/commit/b57c3779932823088e81367b4cf76e02fe1ed009) tells what one board can hide. Here is a composition test: **the single-board uniform spectral transcript is not a congruence for matrix multiplication, but mixed length-two traces recover exactly what arbitrary length words can see.**

## A hostile invertible binary pair

Use the following two matrices, with the row and column labels kept fixed:

    A = [1111; 0010; 0100; 1000]
    B = [0001; 0011; 0101; 1001].

Both have determinant one. Every labeled column registration gives identical characteristic polynomials for A and B. Yet trace(AA)=5 and trace(BA)=4. In particular replacing just one factor by its uniform spectral twin is already visible on the identity registration of the product.

## The complete two-product read

Work over the reals, in the orthogonal splitting into the constant line and its zero-sum complement V. Write A_i=(a_i,b_i;c_i,D_i), where b_i is a row out of V and c_i a column into V. A registration is 1⊕Q. Individual traces recover a_i and D_i; average over registrations to recover a_i, then the pairwise swap differences recover D_i. Those differences span all operators on V: the matrices (e_i−e_n)(e_j−e_n)^T occur as differences of permutation matrices on the full space and form a basis of the zero-row/zero-column subspace.

For registers Q,W between two factors, subtract the already known pieces from the mixed trace:

    trace(A_i (1⊕Q) A_j (1⊕W)) − a_i a_j − trace(D_i Q D_j W)
      = b_i Q c_j + b_j W c_i.

Hold W fixed and subtract the read at one reference Q₀. These differences recover c_j b_i by exactly the same spanning proof. Conversely holding Q fixed recovers c_i b_j. There is no need to average a factorial bank: differences from any one reference span V endomorphisms and a basis of (n−1)^2 differences suffices. The diagonal c_i b_i can be read this way with i=j or from the second single-board coefficient.

Stack the c_i vertically and concatenate the b_i horizontally. The full array of c_j b_i is one rank-at-most-one outer product on the stacked spaces. If it is nonzero, any two factorizations differ by one common scalar: c'_i=t c_i and b'_i=t⁻¹ b_i for every i. Thus all matrices change by the *same* conjugation diag(1,t I_V), which commutes with every registration. Every polynomial in arbitrarily long registered words, including its full spectrum, is then observationally identical. If the stacked product is zero, either all b_i vanish or all c_i vanish. In either case the whole collection is block triangular and every registered word/polynomial has the same known diagonal blocks regardless of which orientation is used. This proves completeness in the zero case as well.

If one designated anchor has c_h and b_h both nonzero, mixed reads with that anchor alone suffice: c_h b_h fixes its factors up to reciprocal scaling, and c_j b_h and c_h b_i recover all the other factors in that same gauge. This is a synchronization result for the hidden scale, not recovery of individual registered wires or a global shtuka construction. A [marked matching repair](https://github.com/eliottcassidy2000/math/commit/e543137257ac7683d270d44af58e3016faf619f1) solves a different problem, literal entry recovery.

## Exact check of the hostile pair

The common total is seven. The row sums of A are (4,1,1,1), and its column sums are (2,2,2,1); for B they are (1,2,2,2) and (1,1,1,4). Centering, the row direction is scaled by −1/3 and the column direction by −3. Also B−A is a row-plus-column potential, so D is unchanged. This proves the individual spectral equality by conjugation commuting with the registrations. Independent enumeration compares traces of powers 1…4 after each of the 24 registrations (96 exact integer comparisons); Newton identities then give equality of the polynomials. The two product traces above are obtained directly by entrywise multiplication against the reciprocal entries.

The [registered seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa953b5b8806f65aae93f85779a67f59b20ef257) specifies why the middle matching matters for multiplication. The four-by-four binary witness makes the additional point that even all closed single-factor reads leave the relative normalization of *different* factors free.
