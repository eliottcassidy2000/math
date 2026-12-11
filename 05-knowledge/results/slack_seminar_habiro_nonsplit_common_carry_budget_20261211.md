# One nonsplit carry can pay for two different Habiro action depths

December 11, 2026. [Hadamard's minimum-group classification](hadamard_habiro_minimum_carry_depth_and_diagonal_absorption_20261211.md) gives a common split-group upper bound for varied action depths. If one allows a nonzero common carry, there is a sharp residue-budget test in the family with one shared minimal inertia subgroup. In a concrete mixed-action bank this lowers the joint size from the split bound \(3^{10}\) to the exact minimum \(3^9\).

Fix odd \(p\), \(s,D\ge1\), and write \(n=s+1,m=D+1\). At each place let \(\beta_r=\min(v_p(r-1),n)\) and \(\kappa_r\) be the separately prescribed mixed Frobenius mark in Fermat's [tame presentation](fermat_habiro_sharp_witness_tame_ramified_depth_20261211.md). Consider an ambient group
\[
 x^{p^n}=1,\quad g x g^{-1}=x^{1+p^\beta},\quad g^{p^M}=x^C ,
\]
with \(1\le\beta\le n\), \(M\ge\max(m,n-\beta)\) and \(v_p(C)+\beta\ge n\). At \(\beta=n\) the action is trivial. The quotient of \(C_{p^n}\rtimes\mathbb Z_p\) by the indicated central relation has order \(p^{n+M}\).

Require the inertia image at every local place to be the *whole* \(\langle x\rangle\). A detecting local map exists if and only if there is an integer \(k_r\) with \(0\le k_r\le M-m\) such that, writing \(\ell_r=M-k_r\),
\[
 \min(n,\beta+k_r)=\beta_r,\qquad
 \min(n,\ell_r,v_p(C))
   =\min(n,\ell_r,v_p(\kappa_r)+\ell_r-D).
\]
At a fixed \(\beta,M\) this is simply the intersection of the allowed carry-valuation sets for the different places, not the largest separate split budget.

**Proof.** Inertia maps to a unit power \(x^v\), and a lift of Frobenius maps to \(x^u g^{p^k w}\), \(w\) a unit. The first equality allows \(w\) to match the conjugation action, since principal units mod \(p^n\) are cyclic. The local residue index is \(p^\ell\); if \(\ell<m\), the independent local lower bound in Fermat's theorem excludes detection. The restricted group has inertia \(C_p\); its generator \(Y\) over residue order \(p^{\ell-D}\) acts trivially on it. If \(Y^{p^{\ell-D}}=1\), the restricted group is \(C_p\times C_{p^{\ell-D}}\) and the two independent characters detect the square. Otherwise it is cyclic, and its cyclic character lifts a digit: its inertia image has order \(p\), and the tame relation permits order \(p^2\) since \(v_p(r^{p^D}-1)\ge2\). The same next-digit test as in the minimum classification makes it blind.

By the power formula in this group, the exponent of \(x\) in that top power of \(Y\) is
\[
          v\kappa_r S_{\ell-D}(r^{p^D})+
             u S_\ell(r)+w C\pmod{p^n},
 \qquad S_j(q)=\sum_{i=0}^{p^j-1}q^i .
\]
For odd \(p\), \(v_p(S_j(q))=j\) when \(q\equiv1\bmod p\), including \(q=1\). The free \(u\) absorbs exactly multiples of \(p^\ell\), and the free unit \(v\) can match any unit part of the remaining nonzero residue. This gives precisely the second equality. Both choices are independent of the action match. Globalization uses the same [solvable Grunwald theorem](https://doi.org/10.1007/BF01390030) over \(\mathbb Q\) as the original construction.

**Strict example.** Take \(p=3,\ n=m=4\), so \(s=D=3\). At \(r=19\), take \(\kappa=3\) (action depth 2, minimum carry depth 2). At \(r=109\), take \(\kappa=9\) (action depth 3, minimum carry depth 3). Both local marks satisfy normality. Choose \(\beta=2,M=5,C=27\), with \(k_{19}=0,k_{109}=1\). The local residue exponents are 5 and 4, so both required carry valuations become 3. The action \(10\bmod81\) matches \(19\) by power 2 and \(109\) by power 3. The group has order \(3^9\). No \(3^8\)-point group works: each local map would have to be onto, whereas their minimum quotient derived groups have different sizes (9 and 3). The earlier split construction uses \(3^{10}\). This proves an exact joint minimum here without asserting that every optimum for general banks retains the same inertia subgroup.