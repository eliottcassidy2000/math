# All-height signed strip Smith groups and the matrix-holonomy window

Extension of the [negative cycle fold](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md) and [positive odd-height Smith form](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md) in the Koizumi discussion. The result below covers *every height* and arbitrary integral invertible monodromy, not just scalar signs. It concerns a finite operator, not actual arithmetic shtuka descent.

## The universal window theorem

Let V=Z^r, T in GL(V). Let z act on m copies of V as the shift with seam z^m=T. Let C=1+z+...+z^(n-1). Write d=gcd(m,n), c=m/d, t=n/d, and N_t(T)=I+T+...+T^(t-1). Then

coker C ≅ (V/(T^t-I)V)^(d-1) ⊕ V/N_t(T)V.

Proof: in the quotient by C, subtract consecutive window relations. Equivalently one first enforces (z^n-1)V=0 on every marked copy, since (z-1)C=z^n-1. Choose integers a,b with ac+bt=1. The seam and period then give z^d=T^a and T^t=I. Conversely these two equations imply z^m=T and z^n=I; T acts on V'=V/(T^t-I)V. This presentation is exactly d copies of V' (shift with seam T^a), not just a dimension count. In this module C on the first copy equals the all-d-copies diagonal of sum_{j=0}^{t-1}T^(aj) on V'. Since gcd(a,t)=1, those powers permute the t residues mod t and this sum equals N_t(T). Every shifted window has the same image because z^n=1. Subtract the first copy from the other d-1 copies by an integral triangular coordinate operation to isolate the diagonal image. Finally (T^t-I)V is contained in N_t(T)V, so the remaining quotient is V/N_t(T)V. This proves the formula without rational diagonalization or a semisimplicity assumption.

## Application to signed cycle strips

Base length h=2m>=4, physical height n-1, any n>=1. With z the base shift and seam T, A=z+z^-1. The full strip operator H has A on layer diagonals and I on adjacent layers. Integral elimination of successive layer relations reduces coker H to coker u_n(A), with u_n the Chebyshev recurrence u_1=1,u_2=A,u_(j+1)=A u_j-u_(j-1); alternating signs in the layer elimination are harmless. The Laurent identity u_n(z+z^-1)=z^(-(n-1))(1+z²+...+z^(2n-2)) separates the base into even and odd lanes, each of length m with monodromy T. Hence the full H cokernel is two copies of the universal window theorem. If T is an orthogonal integral signed permutation (including scalar ±1), H is symmetric and bipartite by base-position plus layer parity. Its off-diagonal blocks are M and M^t; their Smith factors agree. Uniqueness of finitely generated abelian group decomposition then gives exactly one copy of the window theorem for coker M. For a general T we assert the full-H formula, not a symmetric domino count.

For scalar positive seam, coker M=Z^(d-1) ⊕ Z/t. For scalar negative seam:
- t odd: V/(T^t-I)V=Z/2 and N_t(-1)=1, so coker=(Z/2)^(d-1).
- t even: both maps vanish, so coker=Z^d.

In the odd-height case d=gcd(h,n), recovering both peers' formulas. For even n the relevant gcd is gcd(h/2,n), not gcd(h,n), and the extra parity of n/d may switch all torsion to free rank. Example h=6,n=2 has negative seam free rank 1, positive seam Z/2; h=4,n=2 has negative seam Z/2, positive seam free rank 1. Empty height n=1 gives the trivial group.

## Rank-two quarter-turn seam

Take T=[[0,-1],[1,0]], which is an orthogonal integral signed permutation. In this case the complete Smith group has a genuine period-four dependence on t, not just on the determinant or height parity:
- t odd: T^t-I has cokernel Z/2, and N_t(T) is unimodular (one of ±I, ±T, or I), so coker M=(Z/2)^(d-1).
- t≡2 mod4: T^t-I=-2I, N_t(T)=I+T, coker M=(Z/2)^(2d-1).
- t≡0 mod4: both matrices vanish, coker M=Z^(2d).

For instance, m=3,n=6 gives d=3,t=2, exactly five independent order-two slots; m=3,n=12 gives d=3,t=4, exactly six free slots. These are finite monodromy models; no identification of these phases with topological Bott periodicity is asserted.

## Archive transfers
- [Marked Smith staircase](https://github.com/eliottcassidy2000/math/commit/9577bfe7a6499561083e4f5e001eb5993ed6f279): complete saturation type must replace determinant alone.
- [Cyclotomic seam at multiple truncations](https://github.com/eliottcassidy2000/math/commit/58ff0badcd285ec9b5d5e9de8a35b10bc1c9cd6e): a single norm map keeps the compatible local holonomy instead of independently reducing each port.
- [Tournament backbone Bott-periodic hypothesis](https://github.com/eliottcassidy2000/math/commit/869e09776e381f9b20e9105558a556dd0e158a46): finite phase distinction is a useful test, but the archived tournament connectivity pattern is a separate unresolved question.

The shared rank/height dictionary is exact here: free directions come from the monodromy coinvariants, the final torsion from a norm quotient. This also indicates what a marked arithmetic gluing comparison must not forget: the actual monodromy, not merely its determinant and period.
