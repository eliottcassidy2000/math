# One marked integral lift: exact companion height, and a linear–quadratic split

**PROVED** for rank-two unimodular integral frames, in one fixed real frame: an exact minimizer with one primitive column fixed; a criterion for linear-height lifts of a repeated integral comparison; explicit sharp quadratic examples and a two-prime family where independently bounded local representatives have quadratically expensive common lifts. This is an arithmetic comparison test, not an abc or Szpiro inequality.

The closest predecessors are the [CRT criterion and exact translation cost](integral_comparison_tower_simple_groups_m24_ogg_20261209.md), the [Tate packet's marked unipotent](elliptic_integral_comparison_tate_isogeny_20261209.md), the [bounded synchronization hostile](../../session200/height-bounded-source-lifting/PROOF.md), and the [two fixed Farey marks](six_site_zeta_farey_joint_marks_20261130/README.md). The [one-point polynomial comparator](stepanov_projective_comparator_sharp_degree_20261209.md) paid for local precision in polynomial degree; here degree is fixed and the burden appears in lifting the determinant. The broader context is [optimal lifting for congruence groups](https://msp.org/ant/2023/17-3/ant-v17-n3-p05-s.pdf): typical small-lift bounds are not bounds for every congruence class. All the examples below are proved directly.

Throughout, row and column labels are fixed; we do not replace the real norm with norms in independently chosen local bases. Write \(H(A)=\max_{i,j}|A_{ij}|\); in the first section use the Euclidean norm of each column, explicitly indicated.

## 1. Positive result: exact simultaneous lift on a marked primitive line

Fix a **single integral primitive marked column** \(u\in\mathbb Z^2\) and an oriented determinant-one frame. At each selected modulus \(p^{r_p}\), prescribe the companion \(v_p\) with \([u,v_p]=1\) there. Choose once \(v_0\in\mathbb Z^2\) with \([u,v_0]=1\). Every integral companion is \(v_0+t u\) for \(t\in\mathbb Z\); modulo \(p^{r_p}\), every prescribed companion is \(v_0+t_p u\) for a unique \(t_p\). This uses the invertible basis \((u,v_0)\) over the residue ring, not an independently fitted local vector. Put \(M=\prod_p p^{r_p}\), and combine \(t_p\) into the unique residue \(t_0\bmod M\).

Let \(J\) rotate counterclockwise by \(90^\circ\), write \(L=\|u\|_2\), \(\theta=(u\cdot v_0)/L^2\), and put \(\delta=\operatorname{dist}(\theta+t_0,M\mathbb Z)\). The exact least possible Euclidean norm of the second column is
\[
                 \min\|v\|_2=\sqrt{L^{-2}+L^2\delta^2}.
\]
Indeed \(v_0=Ju/L^2+\theta u\) since the determinant is 1, and allowed shifts have \(t\equiv t_0\bmod M\). Round once in that progression and use the resulting common column at every place. This gives the explicit upper bound \(\sqrt{L^{-2}+L^2 M^2/4}\) and a stronger certificate whenever the combined shear is closer to the real optimum. A budget \(B\) for the maximum of the two column norms is met iff \(L\le B\) and the exact displayed norm is at most \(B\). Replacing \(v_0\) by another companion shifts \(\theta\) and \(t_0\) oppositely, so the answer is intrinsic to the chosen \(u\), local comparisons, and real metric. For \(u=(1,0)\) this is the translation calculation in the earlier atlas, now extended to any primitive anchor. It is not a minimization over unmarked choices of first column.

## 2. A same-frame criterion: linear cost exactly when an integral nilpotent is available

Fix a modulus \(L_0\) and an entrywise residue \(X_0\) modulo \(L_0\). For increasing positive depths \(m\), prescribe
\[
        A\equiv I+mX_0\pmod{mL_0},\qquad A\in\operatorname{SL}_2(\mathbb Z).
\]
Equivalently \(A=I+mX\) with \(X\in X_0+L_0\operatorname{Mat}_2(\mathbb Z)\). The identity that ties degeneration to the real cost in this exact frame is
\[
             \operatorname{tr}X+m\det X=0,\qquad
             \operatorname{tr}A=2-m^2\det X .
\]
There are two possibilities:

* If the residue coset contains a traceless nilpotent integer \(N\) (allow \(N=0\)), the single choice \(A_m=I+mN\) works for all depths and \(H(A_m)\le1+mH(N)\). It preserves one primitive line whenever \(N\ne0\), and the companion formula above can additionally optimize the lift on a fixed line.
* If there is no such \(N\), every actual common lift has \(\det X\ne0\), hence \(H(A)\ge(m^2-2)/2\). In particular local admissibility of the residue frame does not suffice for linear-height lifts. This assertion allows levels with no lift; the examples in the next sections are admissible at every stated level.

The condition is an explicit integral one: any nonzero traceless nilpotent integer matrix has the form \(N=t u(Ju)^{\mathsf T}\) for primitive integral \(u\) and nonzero integer \(t\). The rows of the representing column factor are integral multiples of \(u\) because \(u\) is primitive and spans the image line; the row covector kills \(u\) by nilpotence and is an integral multiple of \((Ju)^{\mathsf T}\). Conversely these matrices have \(N^2=0\). Thus a surviving rank-one direction is a concrete certificate, not a promise to pick a different frame at each prime. Trace and determinant themselves are unchanged under common conjugation; a bounded integral change of the real frame does not remove the quadratic lower scale.

## 3. A sharp diagonal obstruction at one precision

Let \(M\) and \(d\) be positive integers with \(0<d\le M/2\). Define
\[
       c=d^2/M,\qquad t=\gcd(d,M).
\]
Assume \(c\) is a positive even integer and \(M(t-2c)>2d+4\). For the marked target \(A\equiv D_d=\operatorname{diag}(1-d,1+d)\bmod M\), the exact minimum entry height in \(\operatorname{SL}_2(\mathbb Z)\) is
\[
                            1+d+d^2/2.
\]
In particular the modulus hypotheses ensure \(D_d\) is a determinant-one residue matrix. An attaining lift, with \(x=d^2/2\), is
\[
             A_d=\begin{pmatrix}1-d+x&x\\x&1+d+x\end{pmatrix}.
\]
Indeed \(x\equiv0\bmod M\) and \((1+x)^2-d^2-x^2=1\).

For the lower bound let the diagonals of any lift be \(1-d+Mu,1+d+Mv\), its off-diagonals multiples of \(M\). The determinant identity read at the **next squared modulus**, \(M^2\), forces
\[
                       u+v+d(u-v)\equiv c\pmod M.
\]
In particular \(S=u+v\equiv c\pmod t\). If \(S\ne c\), then the modulus implies \(|S|\ge t-c\) (since \(t>2c\)); half the absolute trace is \(\ge M(t-c)/2-1>1+d+d^2/2\). For \(S=c\), the average diagonal entry is \(1+d^2/2\), and the half difference is \(d-M(u-v)/2\). As \(c\) is even, \(u-v\) is even. For \(d\le M/2\) its absolute half difference is at least \(d\), attained at \(u=v\). This proves sharpness without assuming each entry was lifted by its smallest representative.

**The obstruction survives projectivization at 2.** Take \(M=2^r\), \(r\ge5\), and \(d=M/4\). The minimum among all integral unimodular matrices matching the **projective** target of \(D_d\) is still \(1+M/4+M^2/32\). A determinant \(-1\) lift is impossible modulo 4 since the target has determinant 1 and a unit square cannot be \(-1\). The scalar roots of unity of square 1 modulo \(M\) are \(\pm1,\pm(1+M/2)\); this follows from the valuations of the two factors of \(\lambda^2-1\) for odd \(\lambda\). Multiplying \(D_d\) by \(1+M/2\) interchanges its two diagonal entries modulo \(M\); each of the four normalized representatives is therefore accounted for by global negation and interchange of axes, both preserving the entry norm and determinant. The lower bound applies to each. At the same \(M\), the shear \(U(M/2)\) is also identity modulo \(M/2\), but has optimal projective height \(M/2\) by the translation calculation. The two local directions have identical first visible precision and sharply different lift costs.

**Odd and composite moduli.** For a fixed odd prime \(p\ge11\), take \(p^2\mid M\), \(d=2M/p\). Then \(c=4M/p^2\) is even, \(t=M/p\), and all the inequalities hold. The exact marked determinant-one height is \(1+2M/p+2M^2/p^2\). If \(M\) is a single prime power with \(p\equiv3\bmod4\), this is also the projective minimum: determinant \(-1\) is excluded and the only possible determinant-one normalizing scalars are \(\pm1\). No prime-in-progression hypothesis is needed.

## 4. Two individually cheap local charts can force a quadratic global lift

Fix \(p=11\), \(C=3^{5j}\), \(j\ge1\), and \(M=121C\). Prescribe identity modulo \(C\), and the fixed matrix \(D_{22}=\operatorname{diag}(1-22,1+22)\) modulo 121. The local lift heights are **bounded independently of \(j\)**: identity at 3, a fixed finite matrix at 11. Since \(C\equiv1\bmod11\), the CRT target is exactly \(D_{22C}\bmod M\). The exact common determined-frame height from the theorem is
\[
                               242 C^2+22C+1 .
\]
These are only two places; the growth is not due to adding more nontrivial local matrices.

Even if scalar gauges are allowed separately for the two local projective targets, the common cost remains \(\Theta(C^2)\) (no assertion of the same leading constant). The determinant is still \(+1\) by reduction at 3. Negate globally if needed to normalize \(A\equiv I\bmod C\), and write \(A=I+C X\). At 11 the only remaining determinant-one scalars are \(\pm1\). For the plus sign \(X\equiv\operatorname{diag}(-22,22)\bmod121\) and therefore \(\det X\equiv-4\cdot121\bmod 11^3\): the two off-diagonal entries are both divisible by 121 and each correction to the two diagonals contributes a factor \(11^3\). For the minus sign \(X\equiv-2 C^{-1} I\bmod 11\), so its determinant is nonzero modulo 11. In either case \(\det X\ne0\). The same-frame trace identity now gives \(H(A)\ge(C^2-2)/2\). Thus discarding scalar signs at each place cannot repair the wrong growth exponent.

**Finite control.** At \(M=32,64,128,256\) in the dyadic projective example the exact heights are \(41,145,545,2113\). One can replay the lower test by looping over the four scalar representatives, over diagonal entries bounded by the explicit candidate, and requiring \(A_{11}A_{22}\equiv1\bmod M^2\). These finite checks are not used in the proof.

## 5. What to keep in the candidate definition

The rank-one modification and its actual integral anchor are an input to a positive height bound, not something that may be chosen differently in each chart. The new hostile example is stronger than a failure of a particular CRT algorithm: even a noncentral projective comparison can make the first invisible determinant obstruction feed into the real trace quadratically. A definition based on gluing all locally cheap frames and then quoting a single uniform bound would already fail here.

A concrete next test on the elliptic packet is to identify a globally marked parabolic direction coming from a comparison section (or replace it by a rigorous invariant of the relative lattice), check it in all finite places, and estimate the **single real shear residual** in Section 1. A family permitting full semisimple mismatch must explicitly pay or cancel the trace bill in Section 2. This does not prove that all useful arithmetic comparison sections are rank-one, or bound the conductor of a curve. It gives an exact criterion and a sharp obstruction to use before applying a global norm estimate.
