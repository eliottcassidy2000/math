# Pass181 — close the twin-prime survivor by reduction at p
Roots: cyclotomic-jet-to-growing-residue-wheel, balanced-cut-prime-power-cyclic-blind-digits, common-gaussian-rank-trace-inversion. Independent pure mathematics.

Close pass180's surviving case q=p+2, L=Ap+q<pq, A>=1 odd, M=L+1>3q²/4. After phase switching, W²=MI+q conjugate(W), W a Hermitian cube/prime-phase matrix with entries in μ_p, n=L+2. It commutes with its conjugate; f(x)=(x²-M)/q permutes its spectrum and has only fixed and period2 points. A nonfixed pair contributes sum -q with equal multiplicities. Fixed roots are x=(q±sqrt(q²+4M))/2.

First show fixed discriminant nonsquare throughout the surviving range. If square, x roots q+b,-b with b>=1 integer and M=b(q+b). Since M=Ap+q+1, modulo p this forces (b-1)(b+3)=0. Also b<p by M<pq+1. Hence b=1 (A=0 impossible) or b=p-3. For twin primes p>=11, (p-3)(2p-1)>pq+1 since p²-9p+2>0. The only smaller twin pairs (3,5),(5,7) fail M>3q²/4 and M<pq+1. Thus sqrt(q²+4M) irrational.

Trace zero implies the fixed roots must occur equally often, since all nonfixed pairs contribute integral multiples of -q. The same trace equation then forces fixed and nonfixed counts equal. Hence each fixed root has multiplicity n/4.

But reduction modulo the unique prime over p in Z[ζ_p] sends W to J-I, whose characteristic polynomial in F_p is (T-(n-1))(T+1)^(n-1). Here n≡4 mod p, so there is exactly one root at 3, and remaining roots at -1. The fixed-eigenvalue polynomial modulo p is T²-2T-3=(T-3)(T+1), with distinct roots for odd p. The period2 polynomial T²+qT+q²-M reduces to (T+1)². Reducing in an algebraic closure of the local field therefore forces exactly n/4 copies of the root 3, contradiction since n/4>1. No existence assumptions were used. 

Combined result: for L<pq, **no** phase-μ_pq Hermitian conference with exactly one q-cycle per pair can occur. In the unique length decomposition pA+qB=L, pure cases also fail, so only A>=1,B>=2 remain. The argument is a literal integral-defect bridge, converting an Archimedean spectral ambiguity into a residue multiplicity that cannot glue. Peer Gauss's two-lie path-first restriction similarly illustrates why a protected named coordinate may survive a coarse scalar read.
