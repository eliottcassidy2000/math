# Matrix Frobenius return: the exact Smith test for a marked complement

This extends the [two Witt lines test](shannon-witt-frobenius-retraction-smith-obstruction-20261218.md) to arbitrary graded ranks and nonconstant coefficients. A matrix Jordan seam can postpone the first failure beyond every individual eigenvalue-gap test.

## The return controls all integral defect directions

Let O=W(F_(p^f)), with arithmetic Frobenius σ, and let E,F be free O-modules of ranks r,s. In fixed bases take a σ-semilinear transport with block matrix

    [ A  C ]
    [ 0  B ]

where A,B are invertible after inverting p. A complement given by a graph X:F→E is invariant exactly when XB−Aσ(X)=C. Suppose A=p^t A0 and B=p^t B0, with t≥0 and at least one of A0,B0 unimodular. Set d=rs. If B0 is unimodular, define the O-linear map T(Y)=A0 Y B0^(-1) on the matrix module and define the ordered return
     
    M = T σ(T) ... σ^(f−1)(T).

The map D:X↦XB−Aσ(X), viewed on a free Z_p-module of rank fd, has precisely (f−1)d Smith exponents t, together with the d exponents t+e_i where e_i are the O-Smith exponents of I−M. The ∞ convention is for an exactly zero factor. If only A0 is unimodular, use the reverse semilinear recurrence X=σ⁻¹(A0⁻¹ X B0)−σ⁻¹(A0⁻¹ C/p^t) and its reverse return instead. Both versions include distinct slopes when one normalized block is invertible; no assertion here when neither normalized block is invertible.

First test C∈p^t Mat(O). For B0 invertible put U=(C/p^t)B0⁻¹. An exact read in Mat(O) after scalar extension is

    S = U + Tσ(U) + ... + Tσ(T)...σ^(f−2)(T)σ^(f−1)(U).

An invariant splitting exists iff S is in im(I−M) on the O-matrix module. The same test works after truncation for D/p^t. Thus if all e_i are finite, passing modulo p^(t+max e_i) suffices for an exact integral split. If any e_i=∞, the corresponding read must vanish exactly; there is no unconditional finite precision cutoff in those directions.

## Why the cyclic elimination descends

Base-extend D/p^t from Z_p to O. The split unramified algebra O⊗_(Z_p)O≈∏_(i mod f)O uses maps a⊗b↦a σ^i(b). Frobenius on the second factor shifts the cyclic coordinates by one. Right-multiplying each output by σ^i(B0)^(-1) gives the block cyclic system X_i−σ^i(T)X_(i+1)=σ^i(U). Eliminate all but X_0 by repeated substitution; each elimination uses an identity pivot of size d. The last block is I−M with right-hand side S. Unramified scalar extension keeps every original Smith exponent, since p is a uniformizer on both sides. Membership in the image also descends: an original right-hand side maps to zero in the extended cokernel exactly when its class was zero already, by faithful flatness. No dividing by f, choosing a geometric eigenbasis, or using a determinant alone is involved.

## A delayed obstruction invisible to all scalar gaps

Already over Z_p take r=2, s=1, A=I+p^a E_12, B=1+p^b, with 0≤a<b. Both graded operators are units and both eigenvalue gaps have valuation b. But D is the ordinary matrix p^b I−p^a E_12, whose Smith exponents are a and 2b−a. The right-hand side C=(0,p^(2b−a−1)) passes modulo p^(2b−a−1) (it is zero there) and fails modulo p^(2b−a): the explicit mixed read is C₂+p^(b−a)C₁, which must be divisible by p^(2b−a), along with C₁ divisible by p^a. Adding the nonzero graph coboundary D(0,1) gives the same first failure with nonzero earlier residues whenever 2b−a−1>a. For fixed b the first failure ranges from b+1 to 2b as a ranges from b−1 to 0, despite identical eigenvalue gaps and determinant valuation.

This is an integral comparison rule for the marked local return, not the construction of a global absolute shtuka. It identifies the data a proposed transition must carry: the ordered monodromy, its image lattice, and the transported forcing term. The global normed-section nonvanishing estimate and the joint comparison of the released witnesses remain independent requirements.
