# Full Smith reduction for three targets in a valuation arithmetic progression

**Proved.** For binary multiplication masks modulo \(p^e\) with exactly three nonzero targets of valuations \(s,s+d,s+2d\), the complete Smith form reduces to a polynomial on coarse permutation cycles. This extends [Hardy's special triple \((2,3,4)\)](hardy_three_valuation_mask_union_phase_interference_20261210.md). For gap \(d>1\), intermediate Smith exponents can occur between the powers of \(p^d\); the formula keeps those intermediate digits. It also gives the \(p\)-primary form for arbitrary \(p\)-unit weights on the three targets.

Write the target units as \(a,b,c\) and let \(z=ac/b^2\bmod p^{e-s-2d}\), \(P_z\) the permutation multiplying coarse unit labels by \(z\). Put
\[
 q=p^d,\quad f=\varphi(p^{e-s}),\quad g=f/q,\quad h=f/q^2,\qquad
 P=P_z.
\]
For target weights \(u,v,w\in\mathbf Z_p^\times\), replace \(P\) by \((uw/v^2)P_z\) below; no assertion about its other-prime torsion is then made. For the unweighted binary mask the nonzero factors have no other-prime torsion by [the localized rank theorem](multiplication_mask_many_nonzero_valuations_localized_smith_rank_20261210.md).

Define the polynomials
\[
 \begin{split}
 &U_0(x)=1,\quad U_{-1}(x)=0,\quad U_j(x)=-U_{j-1}(x)-xU_{j-2}(x)\quad(j\ge1),\\
 &A_t(x)=[v^t]\frac{(1+xv)^2}{1+v+xv^2}-(-1)^t\qquad(t\ge1),
       \qquad A_0(x)=x .
 \end{split}
\]
Here \(v\) in the formal coefficient extraction is only a dummy variable. The first three rows of the detector are
\[
               A_1=2x,\qquad A_2=-3x+x^2,\qquad A_3=4x-3x^2 .
\]

### The Smith recipe

Split into \(d\) chains indexed by \(i=0,\ldots,d-1\), with \(t=\lfloor(s-i)/d\rfloor\), so \(t\ge-1\). Take the multiset union of their factors and pad the unused directions with zeros.

- For \(t=-1\), use \(g\) unit factors and \(h\) factors \(q\).
- For \(t\ge0\), first take \((t+1)f\) unit factors. Let \(\sigma_1,\ldots,\sigma_h\) be the Smith \(p\)-exponents of \(A_t(P)\), **capped at \(d\)** (a zero Smith factor is treated as exponent \(+\infty\) before capping). The remaining factors are
\[
 \begin{array}{ll}
       p^{dt+\sigma_j},\quad p^{d(t+2)-\sigma_j}&(1\le j\le h),\\
       p^{d(t+2)}& h\text{ more},\\
       p^{d(t+1)}& (q-2)h\text{ more}.
 \end{array}
\]
At \(t=0\), all \(\sigma_j=0\). At \(d=1,\ t\ge1\), only the rank of \(A_t(P)\) modulo \(p\) is needed. On a permutation cycle of length \(D\) this is a cyclic polynomial test: the nullity is \(\deg\gcd(A_t(x),x^D-1)\) over \(\mathbf F_p\). The gcd keeps root multiplicities in bad characteristic.

## 1. The shell splitting is literal over the integers

Rows of valuation \(i\bmod d\) only see columns of valuation \(s-i\bmod d\), since all three target valuations are congruent modulo \(d\). Reindex those row and column shells separately starting at zero. Their new shell sums for the three targets are \(t,t+1,t+2\). In this chart one can relabel the unit addresses by a geometric progression in the **chain** index to normalize the first two units to 1; the third becomes \(z\). No \(d\)-th root in the ambient unit group is needed. For unit weights, rescale rows and columns by powers of \(u/v\) and divide by a common unit to normalize the first two weights to one; the remaining weight is \(uw/v^2\).

Each fine row or column has only \(f\) distinct address functions; the extra lifts above that resolution are exact duplicates and can be subtracted integrally. The last two shells use \(g\) and \(h\) labels. Let \(S\) denote the \(f\)-by-\(g\) reduction incidence, \(R\) the \(g\)-by-\(h\) incidence. Thus \(S^TS=R^TR=qI\). Reverse the first \(t+1\) column shells. The fine block has identities on its diagonal, \(J=SS^T\) one below, and \(K=SRPR^TS^T\) two below. It is integer unit triangular in the binary case, and is unit triangular over \(\mathbf Z_p\) in the weighted case. At \(t=-1\) the analogous middle identity immediately leaves the coarse complement \(-q\) times an invertible permutation or unit multiple.

## 2. Propagators, the exceptional direct path, and Cassini's identity

For \(t\ge1\) the exposed direct block is zero. The inverse fine propagators are coefficients of \((I+vJ+v^2K)^{-1}\); on the span of \(S\) they restrict at distance \(j\) to \(q^jU_j(RPR^T/q)\), and on \(SR\) to \(q^jU_j(P)\). This follows by multiplying the recurrence, using \(JS=qS,\ KS=qS(RPR^T)\). The output couplings to the first exposed shell are \(S\) in fine row zero and \(SRPR^T\) in row one; to the second exposed shell the only coupling is \(SRP\) in row zero. The input couplings are the mirrored \(S^T\), \(RPR^TS^T\), and \(PR^TS^T\) at the other end. Multiplying these couplings against the propagator gives, after dividing the Schur complement by \(-q^t\),
\[
  Z=\begin{pmatrix}
       q\eta I+RAR^T & qRB\\
       qBR^T & q^2 C
     \end{pmatrix},\quad
 \eta=(-1)^t,\quad A=A_t(P),\quad
 B=P(U_t(P)+P U_{t-1}(P)),\quad C=P^2 U_t(P).
\]
For example the top-left polynomial on the middle labels before separating its scalar part is \(U_t+2xU_{t-1}+x^2 U_{t-2}\), which explains the numerator of the generating formula. At \(t=0\) there is one genuine direct coarse path on the first exposed shell. In that case the same form for \(Z\) holds with \(\eta=-1,\ A=P,\ B=-P,\ C=-P^2\).

For \(t\ge1\), Cassini's determinant identity for the recurrence is
\[
 U_t U_{t-2}-U_{t-1}^2=-x^{t-1},
 \qquad (\eta+A)C-B^2=-P^{t+3}.
\]
It follows immediately by induction on \(t\). For \(t=0\) the second identity still holds by direct substitution. Thus the last expression is a \(p\)-unit matrix for every chain, even when the phase makes \(A\) singular.

## 3. Extracting every intermediate \(p\)-digit

In each middle fiber choose a coordinate vector \(e\) and the all-ones vector \(u\). Use \(e,u-qe\) and complete in the sum-zero lattice (the second vector is primitive there). The extra \((q-2)h\) coordinates split as \(q\eta\). In the remaining three blocks, subtract \(q\) times row two from row one to obtain
\[
        Q=\begin{pmatrix}
              q\eta &-q^2\eta&0\\
              A&q\eta&qB\\
              qB&0&q^2C
           \end{pmatrix}.
\]
All displayed entries commute as polynomials in \(P\). Its block determinant is \(q^4\eta((\eta+A)C-B^2)\), a power of \(q\) times a unit, and its block adjugate is divisible by \(q^2\). Thus \(q^2Q^{-1}\) is integral over \(\mathbf Z_p\), and all \(Q\) exponents are at most \(2d\).

Modulo \(q\) the only part of \(Q\) is \(A\), determining all exponents below \(d\). Modulo \(q\), the scaled inverse \(q^2Q^{-1}\), up to an invertible commuting multiplier, has only the block
\[
        \begin{pmatrix}B^2-AC&-\eta B\\-\eta B&\eta(\eta+A)\end{pmatrix}.
\]
This block is equivalent to a unit plus \(A\) times a unit: multiply on the right using columns \((B,C)^T,(\eta+A,B)^T\). Their determinant \(B^2-(\eta+A)C\) is a unit, and the bottom row becomes a unit and zero. The determinant of the original two-block matrix is \(A\) times a unit. Thus the inverse exponents below \(d\) are \(h\) zeros and the exponents of \(A\) below \(d\). Under inversion the original exponents are reflected about \(d\), so the remaining unaccounted exponents of \(Q\) equal \(d\). Restoring the scalar \(q^t\) proves the recipe, including the intermediate exponents for \(d>1\).

## 4. A new principal-depth effect and finite controls

For \(t=4\), \(A_4(x)=-x(x-1)(x-5)\); at 2 this has a repeated root at 1. Thus even when all tame first-digit phases are indistinguishable, the first residual layer can distinguish deeper orders: a length-4 permutation cycle contributes two null directions, not four. Modulo \(2^{10}\), for valuations \((4,5,6)\), phase \(1\) has residual factors \(32^{[16]},64^{[8]}\), whereas phase \(5\) has \(16^{[4]},32^{[8]},64^{[12]}\). Here the exponent in brackets is multiplicity; the fine unit factors are omitted. This is not the simple open-or-closed resonance gate of the earlier \((2,3,4)\) case.

The [integer replay](../../04-computation/experiments/smith_three_ap_valuations_20261210.js) performs 199 compressed integral Smith checks for multiple spacings, including chains with no fine row or with an exposed direct path, and checks weighted \(p\)-primary forms. Phase interactions in more than three labels, or for a genuinely non-arithmetic triple of valuations, are not settled by this Cassini reduction.
