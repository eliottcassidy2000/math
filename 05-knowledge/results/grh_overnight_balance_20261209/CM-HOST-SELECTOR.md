# Where the CM host stops: the auxiliary twist transfers, the cubic class label does not

**Proved:** the cubic target can use an auxiliary rational quadratic twist of the original geometric type, and its off-line zeros are then detected by a positive ramp over prime powers of the Galois closure. But no fixed finite CM embedding-label system can encode the required split-class predicate, even among degree-one prime ideals and even after the auxiliary inert filter. The remaining determinant input is a genuinely nonabelian class reading; this is not a claim that CM theta lifts themselves cannot prove the estimate.

**Inheritance.** The [rational twist selector](QUADRATIC-TWIST-TRANSFER.md) proves the new zero-avoidance input; the [fixed abelian benchmark barrier](ABELIAN-BENCHMARK-NOGO.md) treats a different obstruction (large weighted error after taking the full-line supremum). The repo's [one-sided split-prime test](../grh_split_prime_one_sided_conductor_20261209/README.md) motivates retaining a positive splitter, while [square-orbit Pascal](SQUARE-ORBIT-PASCAL.md) explains how the prime-square and real-character baselines can be removed exactly in a different test. The two relevant pieces of the supplied proof are [the Lean reduction index](https://github.com/lsernau/grh-lean/blob/main/grh/INDEX.md) and [the original announcement](https://alpo.ge/remark.pdf). In the proof's place-label calculation, Frobenius acts in the cyclotomic label and complex conjugation is the fixed flip on the imaginary quadratic component. The argument below isolates the limitation of transferring **just that labeling step**.

## 1. Why changing to arbitrary ideal twists would not have solved this

Write \(F=\mathbf Q(\sqrt{-3})\), \(\omega=(-1+\sqrt{-3})/2\). If an odd rational prime \(q\) splits into \(\mathfrak q\bar{\mathfrak q}\) and \((\pi)=\mathfrak q\), the single-prime quadratic extension \(F(\sqrt\pi)\) is not stable under complex conjugation: \(\pi/\bar\pi\) has odd valuation at \(\mathfrak q\), so it is not a square. Such fields are a natural family for number-field quadratic large-sieve estimates, but **no CM field contains them**. For example \(\pi=1-24\omega\) has prime norm \(601\), is a local square at the primes over 2 and 3, and has this obstruction at 601. An arbitrarily good zero-avoidance theorem for this family would not provide the field needed by the original complex-conjugation geometry.

Here is the subfield fact used throughout. The Galois closure of a CM field is CM: every conjugate field carries the same complex conjugation under each embedding, so conjugation is central on the compositum of all those fields, whose fixed field under conjugation is totally real. Centrality makes every subfield stable under conjugation. A nonreal subfield is therefore CM. Also any quartic CM field containing \(F\) is biquadratic over \(\mathbf Q\): complex conjugation is an involution not fixing \(F\), and it and the involution fixing \(F\) generate the group of order four. It is \(F\) times its real quadratic subfield. The [norm-twist proof](QUADRATIC-TWIST-TRANSFER.md) avoids this pitfall by selecting a rational \(d\) so \(M_d=F(\sqrt{-d})\) is precisely such a CM-compatible auxiliary field.

## 2. A positive inert-filtered probe for the cubic factor

Let \(N=\mathbf Q(\sqrt[3]2,\sqrt{-3})\) and \(A=\zeta_{\mathbf Q(\sqrt[3]2)}/\zeta\). The ordinary characters of \(S_3=\operatorname{Gal}(N/\mathbf Q)\) give
\[
 \zeta_N(s)=\zeta(s)L(s,\chi_{-3})A(s)^2 .
\]
For a selected \(d\ne3\), the extension \(N(\sqrt{-d})/N\) is quadratic, with character \(\eta_{d,N}=\chi_d\circ N_{N/\mathbf Q}\). On the corresponding norm twist the same representation identity gives
\[
 L_N(s,\eta_{d,N})
 = L(s,\chi_d)\,L(s,\chi_{-3}\chi_d)\,(A\otimes\chi_d)(s)^2 .
 \tag{1}
\]
These exact identities include the ramified local factors by Artin induction. In particular the first formula comes from \(\mathbf 1+\mathrm{sgn}+2\mathrm{std}\); the second comes from its tensor product with the independent quadratic character.

For integral ideals of \(N\), put \(\Lambda_N(\mathfrak p^k)=\log N\mathfrak p\), zero off prime powers, and take the established convention \(\eta_{d,N}(\mathfrak p)=0\) when ramified. Define the nonnegative input coefficients and their centered ramp by
\[
 \begin{split}
 P_d(s)&=\sum_{\mathfrak a} \Lambda_N(\mathfrak a)
          (1-\eta_{d,N}(\mathfrak a))(N\mathfrak a)^{-s}
       =-\zeta_N'/\zeta_N(s)+L'_N/L_N(s,\eta_{d,N}),\\
 V_d(X)&=\sum_{\mathfrak a}\Lambda_N(\mathfrak a)(1-\eta_{d,N}(\mathfrak a))
         (X/N\mathfrak a-1)_+-X\log X-c_dX.
 \end{split}
 \tag{2}
\]
Here \(c_d=\lim_{s\to1}(P_d(s)-1/(s-1))-1\). Direct Mellin integration yields \(P_d(s)/(s(s-1))-(s-1)^{-2}-c_d(s-1)^{-1}\), canceling both poles at \(s=1\). The positive degree-one part at a good rational prime \(p\) is precisely
\[
 6\log p\;\mathbf1_{\{p\text{ splits completely in }N\}}(1-\chi_d(p)).
 \tag{3}
\]
The higher norm powers should not silently be discarded in a proof at the square-root scale. Equation (2) is the exact target; (3) identifies the missing label in its leading prime layer.

**Conditional implication with no auxiliary cancellation.** Suppose the one-sided upper bound \(V_d(X)\le C_{d,\epsilon}X^{1/2+\epsilon}\) holds eventually, for all \(\epsilon>0\) and all \(d\) in one admissible progression. Then \(A\) satisfies GRH, taking the supplied Dirichlet line confinement as input. In detail: given any hypothetical off-line zero \(\rho\) on the right, choose \(1/2<\beta<\Re\rho\) and use the twist selector in the box \(\Re s\ge\beta,\ |\Im s|\le|\Im\rho|+1\). Thus (1) cannot cancel it, and \(P_d\) has a genuine pole at \(\rho\). Nor can (1) give an unwanted real pole with \(s>\beta\), since the chosen box covers the real segment and the Dirichlet factors are on the line. Set \(H(X)=C X^\beta-V_d(X)\ge0\) eventually. Its Mellin transform has abscissa of convergence at least \(\Re\rho\); finite changes of \(H\) do not affect poles. By Landau's positivity argument the abscissa must be a real singularity. Above \(\beta\) the only real candidates are untwisted zeros \(\sigma\in(\beta,1)\). At such a zero, \(H\)'s residue has sign \(\operatorname{ord}(\zeta_N,\sigma)/[\sigma(\sigma-1)]<0\), impossible when a transform of an eventually nonnegative integrand approaches the pole from the right. This excludes the right half and the functional equation excludes the left. The bound on \(V_d\) is the missing analytic-arithmetic input.

## 3. The nonabelian class label cannot be carried by a finite CM host alone

The normal closure \(N\) is not CM: its complex conjugation over \(\mathbf Q\) is a transposition and is not central in \(S_3\). Hence it cannot be a subfield of a CM host. More precisely take any fixed finite set of CM fields and a common CM Galois closure \(E/\mathbf Q\) containing them and \(F\), also containing \(M_d\) if desired. Since \(N/F\) is cyclic of degree three and \(N\not\subseteq E\), one has \(N\cap E=F\), so
\[
 \operatorname{Gal}(NE/F)=C_3\times\operatorname{Gal}(E/F).
\]
For every Frobenius conjugacy class of the CM label over \(F\), the three \(C_3\) values therefore have equal Chebotarev density, conditional on that class, even restricted to degree-one prime ideals of \(F/\mathbf Q\) (higher-degree primes have zero prime-ideal density). For the fully split predicate of (3), the conditional probabilities are \(1/3\) and \(2/3\); any deterministic binary rule using only that fixed CM label has conditional error at least \(1/3\). The same holds after restricting to classes whose restriction to \(M_d/F\) is inert. In particular no relabeling or refinement by finitely many CM embedding boards gives the missing selector.

This blocks only a proof by **fixed CM Frobenius labels alone**. It leaves open Hecke correspondences, enlarging the geometric state by a nonabelian local system, or a different arithmetic estimate.

## 4. The right marked operation is return, not averaging

The [repo's tournament relay](../dirichlet_grh_tournament_character_relay_20261208/README.md) can be used here without replacing the class information. For a good prime ideal of \(F\), let \(g=\mathrm{Frob}_{\mathfrak p}\in C_3=\operatorname{Gal}(N/F)\) and let \(P_g\) permute three named ports by multiplication by \(g\). Loop return, not the all-ports sum, gives
\[
 \mathbf1_{\{g=1\}}=\tfrac13\operatorname{Tr}P_g .
\]
Pairing this three-address reading with the two auxiliary parity sheets gives the product \(\mathbf1_{\{g=1\}}(1-\eta_d(\mathfrak p))\) with its original nonnegative input. Rational split good primes have two conjugate prime ideals of \(F\); their \(g\)-values are inverse and the return predicate is identical. Multiplying that combined count by \(3\log p\) gives (3). This is a finite relay conditional on the **actual** prime Frobenius label, not a way of obtaining the label from a CM embedding.

**Why simply projecting to invariants is wrong.** For \(e_0=(I+P_\tau+P_{\tau^2})/3\), \(e_0P_g=e_0\) for every \(g\); the invariant-only evaluation destroys the desired distinction. Instead carry the rank-two integral augmentation lattice \(W=\{(x_0,x_1,x_2)\in\mathbf Z^3:\sum x_i=0\}\), on which \(\operatorname{Tr}(P_g|_W)\) is \(2,-1,-1\). Add the fixed trivial trace \(1\) at the output to recover the positive return count. With basis \(e_1-e_0,e_2-e_0\), a generator has matrix
\[
 M=\begin{pmatrix}-1&-1\\1&0\end{pmatrix},\qquad M^2+M+I=0.
\]
The invariant line plus \(W\) has index exactly \(3\) in \(\mathbf Z^3\); there is no denominator if \(W\) is carried from the start. Over the Eisenstein integers the eigenvectors \((\omega,1),(\omega^2,1)\) span a sublattice with determinant \(\omega-\omega^2\) of norm \(3\). Splitting into the two character lines therefore costs exactly the ramified prime over \(3\) in this model. Modulo that prime the two eigenvalues coalesce and \(M-I\) is nonzero square-zero, so independently splitting the lines at every step is not integral.

For a general free integral lattice \(L\) with action \(\tau^3=1\), \(3L^{C_3}\subseteq(1+\tau+\tau^2)L\subseteq L^{C_3}\); its single projection quotient is 3-primary, killed by \(3\), with length at most \(\operatorname{rank}L^{C_3}\). The next proposed construction is a **prime-marked, equivariant rank-two augmentation block** on the actual theta lattices. It must read the genuine \(C_3\) label, intertwine the chain, and preserve the archimedean and local divisibility budgets while avoiding a fresh diagonalization at each stage. None of those geometry inputs is proved here. This is a concrete transfer requirement, rather than a claim that the determinant theorems A, B, or C have been generalized.
