# Partial tame labels buy an exact number of wild Tate levels

**Result (odd base prime p).** Suppose the complete unmarked prime-to-p paired torsion towers are available, and m=v_p(q)>0 is known to satisfy a=v_p(m)≤B. Add finitely many prime-to-p rails at levels N_i=ell_i^j_i, each with the cyclotomic subgroup mu_(ell_i^r_i) fixed pointwise. Write m=h p^a where p does not divide h. The unmarked towers determine h and the parity of a. Conditional on h, define the following periods:
\[
 e_i=\min(\max(0,j_i-v_{\ell_i}(h)),s_i),\qquad
 T_i=\operatorname{ord}_{\ell_i^{e_i}}(p^2),\qquad T=\operatorname{lcm}_i T_i.
\]
For odd ell use s_i=r_i (r_i=0 yields a trivial period). For ell=2 use s_i=3 if r_i≤1 and s_i=r_i+1 otherwise. The order mod 1 and the empty lcm are 1.

Two candidates already consistent with the unmarked towers agree on **all** the added marked rails if and only if their a-values differ by a multiple of 2T. The least universally sufficient wild depth for this h is
\[
                         k_*=\max(0,B-2T+1).
\]
If the observed parity is fixed in advance, replace B by the largest allowed a of that parity. At depth k use the established degree-p^k wild probe that returns min(k,a). A depth of 0 means no wild probe. For the lower bound even all paired low-ramification diagrams and all full levels through k_*-1 can be indistinguishable. This optimality is in the stated regime of bounded wild depth and specified tame reads; no global bound on a is asserted.

## Proof

Start with the [unmarked all-prime classification](https://github.com/eliottcassidy2000/math/commit/3e370b8beaefa74bcb2357021bb54444c4575f36) (also [independently](https://github.com/eliottcassidy2000/math/commit/f62c551c128bcfbc70692235769b10541d7b0b8a)). It gives h, parity, and the Teichmüller factor. Two candidates therefore have \(m'/m=p^{2z}\) with the same residue unit. The [finite marked square-unit rule](https://github.com/eliottcassidy2000/math/commit/7227376a29051be9e2c408d8cafe99ab0583c80e) (and [parallel partial-mark result](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c)) tests their inertia coordinates by \(a_{\rm gauge}^2m\equiv m'\pmod{\ell^j}\). After removing the common ell-power of h, this requires \(p^{2z}\equiv1\pmod{\ell^{e_i}}\) for the stated marked subgroups. For odd ell and no mark, the ratio itself is already a square.

The Frobenius coordinate imposes no extra restriction on this fiber. Write \(d=\gcd(N,p-1)\). The given ratio \(p^{2z}\) is 1 mod d, so when choosing the gauge square impose it modulo \(\ell^{\max(0,j-v_\ell(h))}\) and impose 1 modulo d. These congruences agree on the overlap. The resulting single residue is a member of the allowed square subgroup: if the inertia modulus is larger, lift \(p^{2z}\) within that subgroup, using the image formula for the subgroup; if d is larger, simply take gauge 1. This preserves the Frobenius coordinate. For repeated levels at one coefficient prime, the same argument takes the maximum of the exponents e_i. Indeed the label of largest order already fixes all smaller labeled roots; working at the deepest observed level and requiring that largest label gives the same e as this paragraph only if that largest label is also retained in the restriction maps to that level. For a nested diagram, first propagate the largest retained label to its deepest level and use that combined pair as a single rail. For independent tests, use the individual pairs as above.

Thus the rail is precisely the congruence z=0 mod T_i, and several rails intersect by lcm. The [sharp wild probe](https://github.com/eliottcassidy2000/abstract-structures/commit/6324750303b83fa67db7064dc1f57995cc4748dc) gives min(k,a). The interval [k,B] is shorter than 2T at k=k_*; it contains at most one candidate of a given residue. Below k the probe has already returned the exact answer.

If \(k_*>0\), take exponents \(a_-=B-2T=k_*-1\) and \(a_+=B\), with periods \(q_\pm=p^{h p^{a_\pm}}(1+p)\). They agree on the indicated tame data. Their ratio is a \(p^{k_*-1}\)-th power in Q_p, and the primitive principal-unit coordinate (logarithm of 1+p divided by p) ensures that over each unramified extension the level-p^j Kummer class has order p^j. Exactly as in the [paired low-ramification functor lower bound](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f), norm down to the maximal unramified subfield confines every visible quotient coordinate to denominator dividing \(p^{k_*-1}\) whenever \(p^{k_*}\nmid e(L/\mathbb Q_p)\). On that entire common domain the rational \(p^{k_*-1}\)-th root of the period ratio supplies one comparison of the point functors fixing the roots, quotient, Weil pairing, and transition maps. It also compares full modules up to p^(k_*-1). Hence none of those weaker reads can distinguish the pair, even adaptively. This extends the [unmarked one-level saving](https://github.com/eliottcassidy2000/abstract-structures/commit/0740a741dd5d3afeef3a81331c42af925c2798dd).

## Two checks

- Over Q_3 with h odd, at level 16 the order-8 label yields e=4 and T=ord_16(9)=2. Wild depth B−3 (or 0) suffices and is sharp, instead of B−1 with just the unmarked towers. The order-4 label gives no extra saving.
- Over Q_5 with h prime to 3, at level 27 label a primitive 27th root. Then T=ord_27(25)=9, because 25≡1 mod 3 but not mod 9. So the required depth is max(0,B−17).
