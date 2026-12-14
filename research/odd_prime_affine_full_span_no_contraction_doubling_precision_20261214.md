# Full-span affine rigidity needs no contracting branch

Keep the labeled map \(H(x)=x/2\) on \(M=\mathbf Z_p^d\), \(p\) odd, and finitely many \(F_j(x)=A_jx+c_j\), where \(A_j\) is integral and invertible over \(\mathbf Q_p\). Write \(W\) for the common transported rational span of the \(c_j\). **If \(W=\mathbf Q_p^d\), the continuous commutant of these maps is trivial, even if all branch matrices are units.** Consequently the unique continuous intertwiner with every intercept negated and \(H\) unchanged is negation. This sharpens the full-span part of the [anisotropic transport theorem](./anisotropic_affine_transport_span_rigidity_20261214.md); it does not assert period saturation when the span is proper.

## Replace a contracting branch with a return of the doubling clock

For a commuting map \(C\), let \(E=C-\mathrm{id}\) and \(T\) be its global period group. It is a closed \(\mathbf Z_p\)-submodule, and the equations are \(E(Hx)=E(x)/2\), \(E(F_jx)=A_jE(x)\). If \(A_jv\in T\) for \(v\in M\), then \(v\in T\) by comparing the two branch images and canceling the injective \(A_j\). Clearing denominators shows that \(V=\mathbf Q_p T\) is invariant under every \(A_j^{-1}\), hence under \(A_j\). For each \(j\), choose a positive \(h\) so that \(\delta=(1-2^{-h})c_j\in A_jM\). The two affine maps \(F_j\) and \(H^h F_j H^{-h}\) differ by \(\delta\) and have the same image. For \(v=A_j^{-1}\delta\), comparing the commutation equations on \(F_j(x-v)=H^h F_j H^{-h}(x)\) gives \(E(x-v)=E(x)\). Thus \(c_j\in V\) and \(W\subseteq V\).

If \(W\) is full, \(T\) contains \(p^BM\) for some \(B\). Choose any \(h>0\) with \(2^h\equiv1\pmod{p^B}\). Then \(E(2^hx)=E(x)\) by periodicity, but \(E(2^hx)=2^hE(x)\) by the labeled doubling equation. The codomain is torsion-free, hence \(E=0\). No branch orbit has to converge to zero. Composing a signed intertwiner with negation reduces to this commutant calculation.

## Finite loss, and sharpness without contraction

Suppose the commutator residuals vanish mod \(p^K\), and the period-construction stage certifies global periods modulo \(p^{K-L}\) whose \(\mathbf Z_p\)-span contains \(p^BM\); for instance \(L\) can be priced by the Smith pullback costs in the anisotropic theorem. In the finite model all integer combinations are periods modulo that precision, and so are their \(p\)-adic limits by continuity (or by finiteness on the finite ring). For \(B\ge1\), write \(o=\operatorname{ord}_p(2)\), \(w=v_p(2^o-1)\). The shortest doubling return modulo \(p^B\) has length \(h=o p^{\max(0,B-w)}\) and \(v_p(2^h-1)=\max(B,w)\), by the usual binomial valuation for an odd prime. The two evaluations of \(E(2^hx)\) now give
\[
    E(x)\equiv0\pmod{p^{\max(0,K-L-\max(B,w))}}.
\]
For \(B=0\), \(h=1\) loses nothing: \(2-1=1\). Iterating the unit map consumes no precision.

The loss \(\max(B,w)\) cannot be improved if the only period information is \(p^BM\). In dimension one take the unit-slope branch \(F(x)=x+p^B\), \(B\ge1\). At precision \(K>B+\max(B,w)\), on the orbit of \(1\bmod p^B\) define
\[
 E(2^j\bmod p^B)=2^j p^{K-\max(B,w)}\pmod{p^K},
\]
and put \(E=0\) on every other orbit. This is well-defined because the return multiplier kills the assigned value modulo \(p^K\); it commutes in the required error equations with doubling and translation, and exactly attains the loss. Moreover \(E\equiv0\pmod{p^B}\), so \(C(x)=x+E(x)\) is a permutation with inverse \(x-E(x)\). The exact inverse-limit map is still uniquely the identity.

For a proper span, contraction does matter to period saturation. Take \(F(x,y)=(x+p^B,y)\) and let
\[
 E(x,y)=(y\,\mathbf1_{\,y\in\mathbf Z_p^\times,\ x/y\equiv0\pmod{p^B}},0).
\]
The indicator is locally constant and fixed by simultaneous scaling by \(2\). Thus \(E\) obeys both equations, even though \(E(0,1)\ne E(1,1)\) and \(p^B(1,0)\) is a period. For this example, at unit \(y\), \(C\) is the identity on all residue disks except \(x\equiv0\pmod{p^B}\), which it translates to the disk \(x\equiv y\pmod{p^B}\); hence that particular example need not be bijective. If a bijection is desired, multiply the first component of \(E\) by \(p^B\); the affected disk is then preserved and translated bijectively, and nonsaturation persists.

The atlas's relative-clock card motivates evaluating a full return instead of replacing the clock by a contraction; the prime-budget card motivates pricing the lost valuation at its own prime; the equal-form gluing card cautions that rational span need not saturate a proper integral period lattice. These are continuous labeled affine maps and modular approximations, not parity-guarded Collatz descent or an absolute shtuka.
