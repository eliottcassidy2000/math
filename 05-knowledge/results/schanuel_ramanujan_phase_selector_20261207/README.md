# Schanuel across the repo: three different kinds of independence

December 7, 2026. Companion [divisor-wall theorem](DIVISOR-WALLS.md): at any rational divisor weight at most two prime walls can meet, unconditionally; at any algebraic divisor weight no two walls can meet under Schanuel. Waldschmidt's historical account supplies the exact Ramanujan ancestry for the unweighted case. This note connects the other historical lines to a physical Pell clock with prescribed modular phase.

## 1. The real orbit can mix while the exact gate stays shut

Use \(A=32+10\sqrt{10}\), \(\lambda=19+6\sqrt{10}\), \(A\lambda^k=u_k+v_k\sqrt{10}\). For any fixed finite collection of integer modulus tests, at any already attained state take its arithmetic progression of return indices \(k=k_0+Lj\); multiplication by \(\lambda\) is invertible modulo every modulus. For the marked initial state on the Ramanujan host \(293318625600\), [the shortest full marked return](../ramanujan_pell_divisor_frontier_20261207/README.md) is \(L=37800\). The real height satisfies
\[
 \log u_k=k\log\lambda+\log(A/2)+O(\lambda^{-2k}).
\]
Thus the leading significands of the actual integer \(u_k\) in prime bases \(p_i\) are read by a torus translation with frequencies \(f_i=\log\lambda/\log p_i\). The return interval \(L\) does not alter a rational rank.

* **Unconditional one-base law.** Each \(f_i\) is irrational: otherwise a nonzero power of \(\lambda\) is rational and, by its norm one, must be 1. In fact Gelfond–Schneider makes the ratio transcendental, but irrationality is all the one-base law needs. Hence in every modular return progression the one-base significand is Benford.
* **Unconditional almost-every-pair law.** In any set of distinct prime bases, each base has **at most one** partner not known by this exact argument to mix jointly; more precisely, the pairs for which \(1,f_i,f_j\) are rationally dependent form a matching. To prove it, suppose base \(p\) had two dependent partners \(q,r\). For each \(b=p,q,r\), write \(f_b=a_b+c_b f_p\) with rational \(a_b,c_b\) and \(c_b\ne0\); for \(p\) use \(a_p=0,c_p=1\). Then
  \[
    f_p\log b=(\log\lambda-a_b\log b)/c_b,
  \]
  and its exponential is algebraic. So the rows \(1,f_p\) and columns \(\log p,\log q,\log r\), internally rationally independent, have all six exponentials algebraic, contrary to the [six exponentials theorem](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf). For example at least two among the three pairs of bases \(2,3,5\) have the joint law. The proof does not decide which candidate pair, if any, is resonant. The four exponentials conjecture already suffices to rule out even one such edge.
* **Conditional all-base law.** The tuple \((\log\lambda,\log p_1,\ldots,\log p_d)\) is rationally independent by the same norm argument and unique factorization. Schanuel would make the tuple algebraically independent since all its exponentials are algebraic. A rational relation on \(1,f_1,\ldots,f_d\), cleared by the product of the base logarithms, would be a nonzero polynomial (the monomials are distinct). Thus under Schanuel every finite list of distinct prime bases has joint Benford law on each return progression.

The equidistribution step uses the Fourier criterion on the torus: average each nontrivial character along the progression, a geometric sum when the corresponding frequency is irrational. The error tending to zero in \(\log u_k\) does not change these averages. In particular, specified leading significand intervals \([a_i,b_i]\) in the chosen bases occur with product frequency \(\prod_i\log_{p_i}(b_i/a_i)\) when joint mixing holds, simultaneously with the preassigned allowable modular state.

Nevertheless [the Catalan/Mordell gate](../catalan_gauss_pell_phase_atlas_20261207/POWER-GATE.md) opens only at \(k=0\) on the decimal ray: \(v_k=10s^3\) gives just \(32^2-10^3=24\). Even simultaneous leading **and** trailing placement, where proved, does not approach a guarantee of absolute equality. This is a sharper model for the overnight [four-port carry test](../overnight_norm_and_selector_20261207/README.md): each local reading can be fully occupied in its own window while the actual integer gate needs a different theorem.

## 2. The two CM unit readings are separate before exponentiating

With \(\varphi=(1+\sqrt5)/2\), \(\beta=3+\sqrt{10}\), the Ramanujan unit is \(U=\varphi^3\beta\). Its conjugate holding \(\sqrt{10}\) fixed while flipping \(\sqrt5\), read in absolute value, is \(V=\beta/\varphi^3\). The two logarithms are a rational invertible change of coordinates from \(g=\log\varphi,h=\log\beta\). Together with any finite list of distinct prime logs they are rationally independent: clear denominators in a real-log relation, use either independent field involution on the multiplicative relation, and take absolute values. The two involutions force the unit exponents separately to vanish, leaving unique factorization of positive rational numbers. In particular the one relative norm \(\beta^2\) drops an actual log direction even though the unmarked trace was 24. On the modular side this is consistent with, but does not imply, the earlier [order \(24\to4\) at 19](../ramanujan_pell_divisor_frontier_20261207/CM19.md).

Under Schanuel one can put both old \(e/\pi\) shadows and the actual CM exponential on the same algebraic-independence ledger:
\[
  e,\ \pi,\ e^{\pi\sqrt{190}},\ \log U,\ \log V,\ 
  \log p_1,\ldots,\log p_d
  \quad\text{are algebraically independent.}
\]
Indeed use inputs \(1,i\pi,\pi\sqrt{190},\log U,\log V,\log p_i\). They are rationally independent: separate the imaginary coefficient, then use Baker's linear independence of 1 and the original independent algebraic logs augmented by \(i\pi\), over the algebraic numbers. In the Schanuel field, \(i\pi,\pi\sqrt{190}\) contribute only one generator over the algebraic numbers, the unit and prime exponential outputs are algebraic, and the two remaining exponential outputs are \(e\) and \(e^{\pi\sqrt{190}}\). Thus the required transcendence degree equals the number of displayed generators. This is not an unconditional proof of algebraic independence or a theorem about elliptic period values.

## 3. Cross-history source map and what each layer buys

| Earlier repo strand | Exact role here |
|---|---|
| March [S91g formal logarithm and product log layer](../logarithm_deep_s91g.out) | Its \(\operatorname{Sym}^2\) observation appears literally on clearing the denominators of a putative two-base resonance. Q-linear independence of the underlying prime logs does not settle that polynomial. |
| July [S138 addition/multiplication and Vieta](../../../07-reflections/vieta-and-where-the-two-arithmetics-split-the-primes-macmini-S138.md) and [S353 quadratic experiments](../../../04-computation/vieta_duality_klein_S353.py) | Trace/norm reconstruction shows why two readings can determine what one loses. Here the two independent real CM readings can be separated explicitly by field involutions. |
| [S636 quadratic carrier](../../../07-reflections/quadratic-pi-e-carrier-s636.md), [S638 transverse fallout](../../../07-reflections/pi-e-lonely-shadow-fallout-s638.md), [S639 atlas](../../../07-reflections/obstruction-carrier-atlas-s639.md) and [S640 product ledger](../../../07-reflections/resonance-product-ledger-s640.md) | Their separation of scalar, shadow, and retained direction becomes a test with a sharp rank: modular phase, leading significant part, and exact landing are not interchangeable. The conditional CM tuple upgrades the old \(e,\pi\) tuple rather than reprising the Vieta disjunction. |
| [Unbalanced Q4 saddle, THM-3226](../../../01-canon/theorems/THM-3226-unbalanced-q4-unequal-saddle-and-transcendence-wall.md) | Its argument bounds the field generated by exponential inputs and outputs under a hypothetical algebraic value. The weighted divisor walls use the same method twice, at ranks six and five. |
| [Central-binomial quarter-series, THM-3012](../../../01-canon/theorems/THM-3012-central-binomial-quarter-series-and-the-spherical-euclidean-wall.md) and [September Collatz cube-swap](../collatz_procgen_20260923_cube_theta.md) | Guardrails: a modular-period or lacunary series is not automatically an exponential/logarithmic-value problem. Neither is settled by the rank arguments here. |
| [Current Pell norm-address sieve](../overnight_norm_and_selector_20261207/NORM-ADDRESS-SIEVE.md) and [apex ordinal ports](../overnight_norm_and_selector_20261207/APEX-ORDINAL-PORTS.md) | Contrast finite marked returns, moving local obstructions, and explicit physical lifts. No implication from Schanuel to Chan–Pak is obtained. |

The actionable distinction is between **no linear resonance**, **no polynomial resonance**, and **a physical inverse**. Six exponentials genuinely replaces part of the conjectural step here, because a dependent-pair cluster would furnish a rectangular matrix of algebraic exponentials. Neither theorem is a substitute for the inverse.
