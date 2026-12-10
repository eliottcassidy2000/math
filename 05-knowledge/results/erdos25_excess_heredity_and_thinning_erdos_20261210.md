# Erdős #25: excess is equivalent to failure of existence

**Proved, reduction, not a solution.** A positive upper logarithmic discrepancy from the finite-prefix Haar limit already refutes the universal assertion of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The initial witness need not itself oscillate: a subfamily with the same distinct moduli and unchanged residues and clocks does. More strongly, if the original discrepancy is \(\Delta>0\), a comeager set of subfamilies oscillates by at least \(\Delta\). Independent \(p\)-thinning almost surely preserves upper discrepancy at least \(p\Delta\); this probabilistic claim does not, by itself, give oscillation.

## Set-up and an exact tail test

For every used positive modulus \(q\) let \(C_q=\{x:x\equiv a_q\bmod q\}\) in \(\widehat{\mathbb Z}\), and let \(D_q=\{n\ge q:n\equiv a_q\bmod q\}\). Put \(D(S)=\bigcup_{q\in S}D_q\) and \(a(S)=\mu(\bigcup_{q\in S}C_q)\). Denote the full family by \(I\), write \(S_{\le K}=S\cap[1,K]\), and use
\[
 h_X(E)=H_{\lfloor X\rfloor}^{-1}\sum_{n\le X,\ n\in E}1/n,\qquad
 f_X(S)=h_X(D(S)).
\]
This normalization gives the same asymptotic densities as division by \(\log X\). Every finite subfamily has logarithmic density \(a(S)\) because its activated union differs from a periodic union only on finitely many integers. Monotonicity and continuity from below imply \(\liminf_X f_X(S)\ge a(S)\).

Let \(\Delta=\limsup_X f_X(I)-a(I)\ge0\). For each finite \(K\), the new exposure \(E_K=D(I)\setminus D(I_{\le K})\) has
\[
 \limsup_X h_X(E_K)=a(I)-a(I_{\le K})+\Delta.
\]
This is exact subtraction of a convergent finite-prefix term, not a union bound over raw tails. In particular a limiting failure of upper-logarithmic finite-prefix approximation is exactly \(\Delta>0\). If \(\Delta=0\), this system has the expected logarithmic density. The converse for this **particular** system is not claimed.

## Every fixed prefix permits recovery and excess

View all subfamilies as the product space \(\{0,1\}^{I}\). Fix the choices through \(K\), say the chosen prefix is \(P\). There are arbitrarily large cutoffs \(X\) at which all the following estimates hold, for any \(\eta>0\):
\[
 |f_X(P)-a(P)|<\eta,\qquad h_X(E_K)>\Delta-\eta .
\]
The choices for \(K<q\le X\) can now make the exact value of \(f_X\) either at most \(a(P)+\eta\) (omit all), or at least \(a(P)+\Delta-2\eta\) (include all). These are cylinder conditions because rules with \(q>X\) cannot fire at the cutoff. In the high case, \(E_K\) is disjoint from the chosen prefix and every one of its hits up to \(X\) arises from one of the newly included rules. No modulus is duplicated or altered.

For extra control, choose cutoffs \(X_j\) recursively in this way with \(K=X_{j-1}\) and \(\eta_j\downarrow0\). Make the finite-prefix estimate hold simultaneously for every possible choice of \(P\subset I_{\le K}\); there are only finitely many. Then at each \(X_j\) the whole block \((X_{j-1},X_j]\) can be kept or omitted by one bit. Every infinite binary choice with infinitely many zeros and ones gives
\[
 \liminf_X f_X(S)=a(S),\qquad \limsup_X f_X(S)\ge a(S)+\Delta,
\]
since \(a(S_{\le X_{j-1}})\uparrow a(S)\). In particular fair independent **block** choices work almost surely, and alternating choices work deterministically. If desired one may prescribe any finite set of initial decisions before starting.

Here is also the exact Baire upper envelope. Define
\[
 L_K(S)=\limsup_X f_X\bigl(S_{\le K}\cup(I\setminus[1,K])\bigr),\qquad
 L_*(S)=\inf_K L_K(S).
\]
The functions \(L_K\) depend on finitely many bits and decrease in \(K\); \(L_*\) is upper semicontinuous. The function \(a(S)\) is lower semicontinuous. Thus each of the conditions \(f_X(S)<a(S)+\eta\) and \(f_X(S)>L_*(S)-\eta\), for fixed integer \(X\), defines an open set. The unions over \(X\ge J\) are dense for every \(J\): in a cylinder prescribed through \(K\), take \(X\) large and omit all further bits for the first condition, or take a large near-maximizer of \(L_K\) and include all the new bits through \(X\) for the second. Taking the countable intersection proves
\[
 \liminf_X f_X(S)=a(S),\qquad \limsup_X f_X(S)=L_*(S)
 \quad\text{for comeager } S,
\]
using the general lower bound and the bound \(\limsup_X f_X(S)\le L_*(S)\). At every \(K\), the disjoint-prefix argument gives \(L_K(S)\ge a(S_{\le K})+\Delta\), and hence \(L_*(S)\ge a(S)+\Delta\). This also proves the claimed generic gap. The universal question is therefore equivalent to zero upper excess in every system. For the original **survivor** set the readings are the complements of the displayed hit readings.

## Independent per-modulus thinning retains excess

Fix \(0<p\le1\). Keep each modulus independently with probability \(p\). Different witnesses can overlap arbitrarily: the only independence used is that of the retention bits.

For each \(K\), find a deterministic large \(X\) with the estimates above (uniformly over all prefixes) and put \(Y=h_X(E_K\cap D(S\setminus[1,K]))\). Each \(n\in E_K\cap[1,X]\) has at least one witness in the tail, so \(\mathbb E Y\ge p\,h_X(E_K)\). Changing one retention bit at \(q\) changes \(Y\) by at most \(1/q\): each interval \([kq,(k+1)q)\) for \(k\ge1\) has one candidate with harmonic weight at most \(1/(kq)\), and the sum through \(X\), divided by \(H_{\lfloor X\rfloor}\), has the stated bound. Reveal the independent bits one at a time. Each martingale increment has magnitude at most \(1/q\), so orthogonality gives \(\operatorname{Var}(Y)\le \sum_{q>K}q^{-2}\le1/K\).

Take \(K_j=2^j\), \(\eta_j=1/j\), and deterministic increasing cutoffs \(X_j\) with those estimates. Chebyshev gives \(\mathbb P(Y<\mathbb EY-\eta_j)\le j^2/2^j\); the sum is finite. By Borel–Cantelli, almost surely \(Y\ge p(\Delta-\eta_j)-\eta_j\) eventually. Add the disjoint selected prefix, whose reading is at least \(a(S_{\le K_j})-\eta_j\), and let \(j\to\infty\). Thus \(\limsup_X f_X(S)\ge a(S)+p\Delta\) almost surely. This argument does not impose the whole omitted blocks that supplied recovery in the preceding proof.

## Scope

The result requires no assumption on how Haar cylinders overlap. It does not exhibit any \(\Delta>0\) for distinct single-residue moduli. The related [multi-residue problem #486 and Wang's construction](https://github.com/ShouqiaoW/erdos/blob/main/486/paper.pdf) allow a different number of residues at each modulus; neither the finite-prefix recovery here nor that multi-residue construction supplies a single-residue excess witness. The next target can be stated narrowly: construct one system whose upper harmonic exposure outstrips its full Haar footprint, or prove this is impossible. There is no need to build both oscillating scales into the candidate.
