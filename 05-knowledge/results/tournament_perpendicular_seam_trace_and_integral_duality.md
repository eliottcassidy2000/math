# Two tournament seams: products, trace duality, and the exact descent boundary

This extends the [matrix/tiling dictionary](../../01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md), the [marked port diagram](../../research/tournament-gluing-binary-matrix-dictionary.md), and the [two-fold sum dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/01a11f43eec4f32317b9d7fb629b80c9045d068b). The perpendicular diagonal is a second boundary matching on the same matrix variables.

## 1. The two exact codecs and composition

Put a fixed directed spine on N ordered tournament vertices. For 0≤i<j<n, put the entries A_ij and A_ji on chord (i,j+1) in two N=n+1 charts (labels start at zero). Those are exactly the free chords. With the diagonal included, use N=n+2 and the chord (i,j+2) for 0≤i≤j<n in both charts. The n distance-two chords record the same A_ii in both charts; equality on these chords, and no other condition, makes a glued pair. Two triangular boards of n(n+1)/2 bits with n shared bits thus have exactly n² free bits. These are labeled charts; unmarked metagraph nodes alone do not identify the matrix.

Let j(i)=n−1−i and J be its matrix. Replacing A by AJ reverses the column shore, so the anti-diagonal becomes the distance-two list in the new charts. The two diagonal reports are disjoint when n is even and share only the central cell when n is odd. In general the overlay of two boundary matchings gives an alternating cycle of length 2d per cycle of length d of their relative permutation, with a doubled edge when d=1.

Treat a matrix as a weighted correspondence between finite named shores. Composition identifies the middle shores and sums products along the resulting two-edge paths: straight registration gives AB, reversed gives AJB. Ranked integer counts, Boolean existence, and residue coefficients are different reads of the same diagram. If the stored arrays are A'=AJ and B'=BJ, inherited ordinary multiplication is A' J B'=(AB)J. The extra J cannot be silently removed. Closing the diagram by the two matchings gives tr(A) and tr(AJ). Sliding a piece around the reflected closure obeys the exact twisted cyclic rule tr(ABJ)=tr(B(JAJ)J).

There is an integral winding algebra for any relative permutation σ. An orbit of length a is R_a=Z[x]/(x^a−1), with x the registered shift. A block from a b-orbit to an a-orbit commuting with σ is determined by the image of 1, which ranges precisely over
    (1+x^g+...+x^(a−g)) q(x) mod (x^a−1),  deg q<g,  g=gcd(a,b).
Indeed the image must be invariant under x^b, and each such translation orbit is a residue modulo g. Compose by multiplying the representing polynomials in the target R_a and summing over middle orbits. This is justified by x-linearity and the annihilator identity for the middle orbit. It is the general relative-cycle version of straight versus reflected closure.

## 2. The reflection-compatible order at 2

Work over Z_2, with C the matrices commuting with J. Over odd-residue DVRs the plus and minus lattices already split because 2 is a unit.

In even size n=2m, order the pairs as two banks, so A=[[U,V],[V,U]]. The split rational charts are X=U+V and Y=U−V. Their exact integral image is the fiber product X≡Y mod 2, of index 2^(m²) in M_m(Z_2)×M_m(Z_2). Multiplication is componentwise but must retain that congruence.

In odd size n=2m+1 put the middle fixed port last. Then A=[[U,V,a],[V,U,a],[b^T,b^T,c]], and the split charts are
    X=[[U+V,a],[2b^T,c]], Y=U−V.
The upper m×m block of X agrees with Y modulo 2; the lower-left row of X is even. These independent conditions, and no others, describe the image. The index is 2^(m²+m) in M_(m+1)(Z_2)×M_m(Z_2). The m extra bits are attached to the fixed port, not to the moving halves. Both formulas recover the original matrix from the congruences and are closed under composition.

## 3. Halving the trace works exactly when there is no fixed port

An integral cyclic trace on C means a Z_2-linear functional τ with τ(AB)=τ(BA). Its duality pairs A,B by τ(AB).

For even n, τ=tr(A)/2 is integral and perfect: on the orbit basis of matrix units it pairs each two-cell orbit with its transpose at coefficient one. The ordinary trace and twisted trace each have an even factor; including both for arbitrary C-valued probes adds nothing, since tr(ABJ) is tr(A·(BJ)) and B↦BJ permutes C.

For odd n=2m+1, m≥1, **no integral cyclic trace is perfect**. The best determinant valuation is exactly 2m(m+1), attained by the ordinary trace. Proof: over Q_2 every cyclic linear functional on the split matrix algebra is α tr(X)+β tr(Y), because trace-zero matrix units are commutators. The free center scalar forces α integral. The moving diagonal blocks force α+β and α−β integral, hence β integral as well. Nonzero α,β give ambient determinant valuation (m+1)² v_2(α)+m² v_2(β), and restricting both arguments to the actual order adds twice the index valuation, 2(m²+m). This lower bound is attained with α=β=1. In natural coordinates the ordinary trace pairs each matrix orbit with its transpose at orbit size, giving one 1 and 2m(m+1) copies of 2. At n=1 the ordinary trace is perfect. This explains a fixed-port obstruction that cannot be repaired by a different cyclic scalar read on the same order.

## 4. What multiplication actually descends to the folded-sum quotient

Suppose only the pair sums from folding about the two diagonals are saved. In characteristic zero the linear ambiguity is
    K = {D : D^T=−D and JDJ=D}.
Indeed the two fold operators are transpose and J-transpose-J; being in both negative eigenspaces gives exactly these conditions. The integer kernel is spanned by the checkerboard differences of the [four-cell result](https://github.com/eliottcassidy2000/abstract-structures/commit/01a11f43eec4f32317b9d7fb629b80c9045d068b); each basis checkerboard is witnessed by two binary boards. This is the skew part of the reflection-compatible algebra, not the whole seam.

For n≥4, **left multiplication by B descends to the complete folded-sum quotient if and only if B=α I+β J**. The right-multiplication condition is identical. Work first over Q, using the two orthogonal eigenspaces of J, each of dimension at least two. K consists of independent skew endomorphisms on those two spaces. The image vectors of skew endomorphisms span each space, so BK⊂K first forces the off-diagonal blocks of B to vanish. On either space, the condition P D=D P^T for every skew D forces P to be scalar: use skew matrix units on all two-planes in a real orthonormal basis (the resulting real scalar is rational for rational B). On a two-plane the diagonal entries must be equal and the off-diagonal entries zero; outside that plane the two participating columns cannot have nonzero entries. Thus B has independently scalar plus/minus blocks, i.e. αI+βJ. Conversely such a B preserves K. For integral B these two parameters are integral by reading a reflected nonfixed pair. Right multiplication follows by transpose. This limit already applies to binary inputs and integer outputs, because each kernel basis direction is a difference of two binary boards.

Even more strongly, for n≥3 with a nonzero checkerboard, imposing folded-sum equality as a two-sided additive-and-multiplicative congruence in the full integer matrix algebra collapses the entire algebra. A checkerboard contains an entry ±1; multiplying by elementary matrix units on both sides places that entry at any coordinate, so the ideal it generates is all of M_n(Z). By contrast the *full paired tilings with named registrations* are an exact codec and have no such loss. This is why the reflected seam can be used inside a product but the folded-sum quotient only survives the sharply smaller continuation algebra.

These are finite/local criteria for an integral comparison, not a global absolute shtuka or a height bound.
