# The twisted cycle strip needs a norm and a power, not a seam sign

Euler's [positive seam](./koizumi-positive-cycle-complete-smith-form.md) and Riemann's [two negative-seam regimes](./riemann-koizumi-negative-cycle-all-height-smith-law.md) are two instances of an integral local-system formula.

Let L be a finite-rank free integral lattice and H an automorphism, placed at the wrap of a cycle of length 2m. Let S be the shift with S^(2m)=H and take A=S+S^(-1). Apply the vertical layer recurrence u_0=0, u_1=1, u_(j+1)(A)=A u_j(A)−u_(j−1)(A). Then u_n(A) is equivalent, by an invertible shift factor, to the n-term geometric window W_n(S²). The two parity shores have the same presentation, so state the result for one shore: the cokernel of W_n(T), where T shifts m slots and wraps by H. The usual scalar symmetric strip gives this one-shore cokernel as its signed biadjacency Smith group. General H is a local-system presentation, not necessarily a scalar symmetric or unweighted tiling count.

Put d=gcd(m,n), a=n/d, b=m/d, C=coker(H^a−I), and N=I+H+⋯+H^(a−1). Then the one-shore presentation is

    coker W_n(T) ≅ C^(d−1) ⊕ coker N.

Proof: W_n implies T^n=I. Combining T^m=H and T^n=I first forces H^a=I on the coefficient lattice. Choose r,s with rb+sa=1. The reduced presentation is exactly d slots over C with T^d=H^r: conversely this relation implies T^m=H and T^n=I, using H^a=I. Now W_n=(Σ_{j<d}T^j)(Σ_{k<a}H^(rk)). The second factor is N on C, since multiplication by r permutes the residues modulo a (including the trivial a=1 case). The first factor applied to slot 0 gives the diagonal vector; applied to any other slot after N gives the same vector, since HN=N on C. Thus the remaining image is the diagonal of N(C), which can be put in one coordinate by an integral shear. Finally (H^a−I)L⊂NL, so C/N(C)=L/NL. This is an exact integral result without dividing by a or by d.

 * H=1: C=Z and N=a, giving Z^(d−1) ⊕ Z/a.
 * H=−1, a odd: C=Z/2 and N=1, giving (Z/2)^(d−1).
 * H=−1, a even: C=Z and N=0, giving Z^d. The gcd here is gcd(m,n), half the physical cycle gcd when this even case occurs.
 * H=[[1,1],[0,1]]: C=Z ⊕ Z/a. For odd a, N=[[a,a(a−1)/2],[0,a]] gives (Z/a)². Thus the full defect is Z^(d−1) ⊕ (Z/a)^(d+1), whereas the same two eigenvalues and determinant on a split identity seam give Z^(2d−2) ⊕ (Z/a)². For even a replace the final two norm factors by Z/(a/2) ⊕ Z/(2a).

Replay: for m=1,…,8, odd n=1,…,11, build the two-register window by shifting each column i<n slots with a block H^number_of_wraps. Gaussian elimination over F₂,F₃,F₅,F₇ gave expected nullity 2d if p|a and d−1 otherwise, all 192 cases. The proof above, not these field tests, fixes the full integral exponents.