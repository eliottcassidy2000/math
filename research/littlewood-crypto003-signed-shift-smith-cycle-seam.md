# 003: Signed cyclic versus anticyclic square-matrix seam

Scope: [000003-fast-mlkem-mldsa](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa) is a cryptographic engineering directory. We examined its top-level manifest only. The following independent integer linear algebra concerns signed shift matrices and is not a transform implementation, cryptographic algorithm, or performance analysis.

Let S be the integer n-by-n cyclic shift, with wrap sign eta in {+1,-1}: S e_i=e_(i+1) except S e_(n-1)=eta e_0. It is orthogonal. For arbitrary s>=1 and epsilon in {+1,-1}, study
L=S^s-epsilon S^-s.
Multiplication by S^s, a unimodular matrix, gives S^(2s)-epsilon I. The underlying permutation decomposes into g=gcd(n,2s) cycles, each length ell=n/g. On any such cycle the product of its signed edge multipliers is eta^(2s/g), since total displacement over an orbit is 2s*ell=(2s/g)n. Write w=eta^(2s/g).

The exact Smith normal form is:
* n-g unit entries, followed by g zero entries if w=epsilon^ell;
* n-g unit entries, followed by g entries 2 if w!=epsilon^ell.

Proof per cycle: the quotient of the free lattice by its relations equates each successive signed coordinate to epsilon times its predecessor. Eliminate ell-1 coordinates using unit pivots; the last relation is (w-epsilon^ell) times the remaining generator up to a unit. This coefficient is either zero or +/-2. Summing independent cycles proves the Smith form. Thus a single wrap-sign mismatch converts an entire free fixed-direction register into precise two-torsion, not a vague change of rank. Modulo 2 the two choices are indistinguishable.

For the skew seam epsilon=+1, L^T=-L. With s=1 and n even, g=2:
- ordinary cyclic wrap gives rank n-2 and two free cokernel coordinates;
- anticyclic wrap gives full rank, determinant 4, and cokernel (Z/2)^2.
For odd n, g=1 and the two wrap signs give the same free rank-one defect. More generally anticyclic full rank occurs exactly when 2s/g is odd, i.e. v_2(n)>v_2(s); otherwise its rank defect equals the cyclic one. In the full rank skew case g is even and determinant is 2^g, consistent with the determinant being a Pfaffian square.

At n=4,s=1 the cyclic skew matrix has Smith [1,1,0,0] and the anticyclic version [1,1,2,2]. They have the IDENTICAL binary shadow. At n=8,s=2 the analogous seam is [1,1,1,1,0,0,0,0] versus [1,1,1,1,2,2,2,2]. This explains a recursive doubling of the missing seam by shift valuation, not just by increasing n.

Three archive roots: [alternating deletion and weighted Smith cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-deletion-and-weighted-smith-cycles.md), [Petersen missing torsion bit](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [binomial Frobenius shortest cycle and mark loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md). The previous size-384/521 Rule90 result used the binary shadow; this exact integral seam shows why the shadow cannot carry a signed-gluing certificate. No cryptographic applicability is claimed.
