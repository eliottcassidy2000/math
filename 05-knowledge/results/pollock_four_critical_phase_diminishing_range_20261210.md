# Four tetrahedra in a prescribed critical phase to exponent 1/198

December 10, 2026. Combines [Gauss's four-term diminishing-range estimate](https://github.com/eliottcassidy2000/math/commit/098855f026a13128acd9c15abf6ea865fc8dfd71), [Parmenides's four-term dyadic phase calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901482032179), and the [content gain for five critical slots](pollock_five_critical_tubes_larger_phase_exponent_20261210.md). Fully critical odd-prime phases let all four sums shed a common factor without losing square-root completion on the intermediate arcs.

Put \(f(t)=4t^3-t\), so \(f(t)/3\) is the tetrahedral number on the even-centered rail. Choose \(R\) prime to 6, with critical roots of \(f\) at every \(p\mid R\). Prescribe four residues \(c_i\bmod R\), each chosen critical at every \(p^a\Vert R\) (the root signs may differ at each prime and slot). Define the eligible progression
\[
    {\cal T}=\{X<N\le2X:\ 3N\equiv\textstyle\sum_i f(c_i)\pmod{R^2}\}.
\]
The congruence is independent of the representatives \(c_i\). Use three physical index lengths \(Z=X^{1/3}\) and one shorter length \(RH\), where \(P=Z/R\) and \(H=P^{10/13}\), with the same smooth nonnegative weights as in the diminishing-range theorem. If \(R\le X^\eta,\ \eta<1/198\), almost every \(N\) in \({\cal T}\) has a weighted positive representation in this exact ordered phase, with relative error \(o(1)\) against its local-density main term. More precisely the number with relative error exceeding \(0<\lambda\le1\) is
\[
                 O_{\epsilon}\!\left(\lambda^{-2}X^{155/156+\epsilon}R^{-19/26}\right).
\]
For fixed slack the exceptional fraction is power-saving. This is a conditional result for a fully critical phase, not a joint law for all moduli or a pointwise four-term theorem.

## Local factors and the two completion scales

In the prescribed phase set
\[
 H_i(y)=\frac{f(Ry+c_i)-f(c_i)}{R^2}
       =4Ry^3+12c_i y^2+\frac{f'(c_i)}{R}y,\qquad
 M=\frac{3N-\sum_i f(c_i)}{R^2}.
\]
At each \(p\mid R\), the coefficient \(12c_i\) is a unit and \(4R\equiv0\bmod p\). Thus for every slot \(H_i''\) is a unit throughout \(\mathbf Z_p\), and \(H_i'\) has a unique simple zero mod \(p\). The primitive complete sums have absolute value \(p^{j/2}\) at conductor \(p^j\) (translate to the critical point and use the same quadratic normal form or digit stationary phase as in the [five-slot density calculation](https://github.com/eliottcassidy2000/math/commit/96c0692ccd234fe97aaafa46272a4b913f4b75d4)). In particular the grouped four-slot coefficient at \(p^j\) is \(O(p^{-j})\). The normalized local density is \(1+O(p^{-1})\), positive with a uniformly positive lower bound at each fixed small prime: the mod-\(p\) equation is a nondegenerate four-variable quadratic, with \(p^3+O(p^2)\) points and a nonsingular solution for every target. For \(p\nmid R\), the affine substitutions and multiplication by the unit \(R^2\) identify the local density with the original four-term one; the individual complete-sum estimates transfer as well. The same pointwise grouped tail \(O_\epsilon(X^\epsilon Q^{-c})\) for some \(c>0\) follows by the original Rankin argument, just adding primes of \(R\) to the exceptional primes in the discriminant. The positive local product is \(\gg_\epsilon X^{-\epsilon}\); to see this, the modified factors are \(1+O(1/p)\), and their reciprocals at sufficiently large \(p\) cost at most \(p^\epsilon\), with the finitely many small primes bounded.

Use major arcs at reduced denominators \(q\le B\), of width \(B/(q R P^3)\), with \(V=H^{1-\delta}\) and \(U=P^{1-\delta}\). The same Poisson arguments complete all slots at \(V\) and the long slots at \(U\). The cubic scale is \(R\), and after division by \(RP^3\) the normalized real profile is unchanged. Substitution back to physical indices gives real factor \(\asymp H/R\); the common-width real integral tails and the grouped arithmetic tail give relative power-saving on the major coefficient. The long completion bound at the intermediate arcs is \(Pq^{-1/2+\epsilon}(1+RP^3|\beta|)^{-A}\) for every slot. At 2 and 3 the primitive sums follow the original affine-transformed sums, with the fixed exceptional depth at 3 harmless. Hence the integrated square on the intermediate arcs is \(O_\epsilon(P^3H^2 R^{-1}V^{-1+\epsilon})\).

## Outer arc gain, and the cost of conditioning on the orbit

Outside the larger arcs, rational approximation to \(4R\alpha\) costs \(R^{1/4}\) in the long Weyl bound, giving \(O_\epsilon(P^{3/4+\delta/4+\epsilon}R^{1/4})\); \(R\ll U\) with slack. For any one long slot and the short slot, the mixed sixth moment is unchanged: the factor \(R\) cancels from the shift bound \(h\ll H^3/P^2\), and the resulting quadratic divisor count is still uniform because all frequencies have polynomial size in \(X\). This applies separately to each of the three long sums. The product of their squared moduli is at most the average of their sixth powers, so the original Hölder bound for one long sum applies to the three potentially different weights and phases. The integrated outer-arc square is therefore
\[
             \ll_\epsilon P^{3-1/52+\epsilon}H^2 R^{1/4}X^\epsilon
\]
with \(\delta\) taken small enough in terms of \(\epsilon\); it dominates the intermediate bound. The main term is \(\gg_\epsilon (H/R)X^{-\epsilon}\), and \(N\mapsto M\) is injective along \({\cal T}\). Dividing the Bessel bound by this squared main scale gives
\[
 \ll_\epsilon P^{3-1/52}R^{9/4}X^\epsilon
   = X^{155/156+\epsilon}R^{-19/26}.
\]
The major contributes a smaller summed squared relative error: taking the Rankin tail with exponent \(1/4\) gives \(O_\epsilon((X/R^2+1)X^\epsilon V^{-1/2})\), absorbing the local lower-bound loss. Here \(V\) is a fixed power of \(P\) close to \(P^{10/13}\), so this is below the Bessel bound throughout the claimed range. Dividing by \(|{\cal T}|=X/R^2+O(1)\) gives the relative bound \(O_\epsilon(\lambda^{-2}X^{-1/156+\epsilon}R^{33/26})\), hence \(\eta<1/198\).

At a fixed \(R\), one can require representations in **every eligible critical box** simultaneously within the union of the eligible target progressions. There are at most \(16^{\omega(R)}=R^{o(1)}\) such boxes and that union contains at least \(X/R^2+O(1)\) targets. A union bound therefore retains the same power-saving threshold. Partially critical phases are not included: a single short slot with unit slope kills the product of complete sums on the inner arcs, but does not by itself bound any individual long sum on the intermediate arcs.
