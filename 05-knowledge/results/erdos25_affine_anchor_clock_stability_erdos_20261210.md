# Erdős #25: affine anchors absorb changes in activation clocks

**Proved.** For arbitrary congruences, replacing activation \(n\ge q_i\) by any rule-specific clocks \(n\ge \tau_i\) with \(|\tau_i-q_i|\le C\) changes the activated union only by a set of logarithmic density zero. Thus adding a fixed integer to every residue preserves the lower and upper logarithmic densities separately. Neither assertion requires assuming [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

More generally, for a fixed pair of integers \(B>0,A\), call a rule *anchored* when \(q_i\mid B a_i-A\). A subfamily covered by finitely many such anchors has logarithmic density equal to its finite-prefix Haar limit, with **arbitrary finite rule-specific activation clocks**. For an arbitrary ambient system, clocks on any subfamily covered by finitely many anchors can be altered without changing the union modulo logarithmic density zero. It even suffices that every hit straddling the two clocks come from an anchored rule. The conclusion is genuinely logarithmic: a one-step change of every clock can change a set on an upper-natural-density proportion arbitrarily close to \(1/2\), and \(1/2\) is the sharp universal upper bound for this one-step change.

## 1. Affine shadow and finite approximation

Fix one anchor. On the positive part of the arithmetic progression \(m=Bn-A\), the unactivated rule corresponds to
\[
 m\equiv B a_i-A\pmod{Bq_i}.
\]
It lies entirely in the stated progression and is closed under multiplication by any \(k\equiv1\pmod B\), since its residue in the new modulus is divisible by \(q_i\). The finitely many \(n\) with \(Bn-A\le0\) can be ignored. When \(A<0\), also discard the finite initial \(m\)'s not corresponding to positive \(n\); equivalently add that lower bound to the activation clocks. This observation is an affine version of the bounded-residue-order condition. In contrast to reduction by a modular inverse, it does not need \(\gcd(B,q_i)=1\).

Here is a direct logarithmic approximation, using the [Davenport–Erdős multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf). Let \(S_B=\{k\ge1:k\equiv1\pmod B\}\). If \(E\subseteq\mathbb N\) is closed under multiplication by \(S_B\), write \(m=du\), where the prime factors of \(d\) divide \(B\) and \((u,B)=1\). On a fixed stratum \(d\) and unit class \(r\bmod B\), put \(T=\{u\equiv r:d u\in E\}\). Then
\[
 T=\mathcal M(T)\cap\{u\equiv r\pmod B\}.
\]
Indeed if \(u=v k\) with \(v\in T\) and \(u\equiv v\equiv r\), then \(k\equiv1\pmod B\). The right-hand side is approximable in upper logarithmic density by finitely many of the rays \(vS_B\): approximate the full set of multiples \(\mathcal M(T)\) by a finite union using Davenport–Erdős, then restrict to the class \(r\). Return to \(m=du\); scaling by fixed \(d\) preserves logarithmic nullity and scales the upper error by \(1/d\). Unretained \(d>Y\) have total harmonic mass at most
\[
 H_X\sum_{\substack{d>Y\\p\mid d\ \Rightarrow\ p\mid B}}\frac1d=o_Y(1)H_X.
\]
This is the tail of a finite Euler product. Thus finitely many rays \(m_0 S_B\) approximate \(E\) from inside.

Apply this to the unactivated affine image of the anchored family. Each selected ray belongs to one original rule: take a witness for its starting point and use the multiplication property of that individual rule. A sufficiently large finite prefix covers the finitely many rays, apart from finitely many points deleted by their clocks. Passing back from \(m\) to \(n\) preserves the limiting vanishing upper error since \(1/n=B/(m+A)\le 2B/m\) eventually. This proves approximation by finite original rules, including after imposing any finite clocks. Finite unions of anchor families preserve this approximation by subadditivity. A finite activated union is eventually periodic, so the common logarithmic limit is its increasing prefix density.

## 2. The points affected by a clock edit

Suppose two systems have the same moduli and residues and possibly different clocks. If a point belongs to just one union, some congruence witnessing that membership straddles its two activation times. Suppose each such rule is in one of a finite set of anchor families (or this is true outside a set of logarithmic density zero). The symmetric difference therefore lies, modulo a null set, in the union of the unactivated anchor sets. By the previous section, choose finite original witnesses whose periodic union approximates these sets in upper logarithmic density to arbitrary accuracy. Those finitely many witnesses are active in **both** systems after a finite cutoff. The symmetric difference is consequently logarithmically null. This statement can also be used when non-anchored straddles have arbitrarily small upper logarithmic mass after retaining more anchors from a countable palette.

In the bounded additive case, a straddling point has \(n=q_i+e\) with \(-C\le e<C\) (enlarge to an integer \(C\) if needed). Thus \(a_i\equiv e\bmod q_i\), with the finitely many integer anchors \((B,A)=(1,e)\). This proves bounded-additive clock stability. Translating a union by \(s\in\mathbb Z\) translates its residues by \(s\) and moves its clocks from \(q_i\) to \(q_i+s\), up to finitely many initial points. Retiming them back to \(q_i\) changes a logarithmically null set; literal translation also preserves both upper and lower logarithmic densities. So shifting all residues gives the claimed covariance, with no existence premise.

## 3. Sharp contrast with natural counts

Raise all clocks from \(q_i\) to \(q_i+1\). The only lost points can be \(q_i\) from rules with residue zero. Write \(Q_0\) for their moduli. If \(q_i\) has a smaller divisor in \(Q_0\), it is still covered by that smaller rule, even after the edit. The difference therefore lies in the primitive part of \(Q_0\), the elements with no smaller divisor in \(Q_0\). In \([1,X]\), a primitive set has at most \(\lceil X/2\rceil\) elements: each chain obtained by fixing an odd part and varying its power of 2 has at most one. This proves the sharp candidate bound \(1/2\) on the upper natural density of the difference.

To approach it, use residue zero and blocks of moduli \((N_j,2N_j]\) at rapidly increasing \(N_j\). By [Ford's divisor-interval bound (the dyadic interval case)](https://annals.math.princeton.edu/2008/168-2/p01), the periodic union of multiples of such a block has density tending to zero with \(N_j\) (apply the uniform bound with \(X\ge N_j^2\), then let \(X\to\infty\)). Choose the block densities summing to less than \(\varepsilon/2\), and choose \(N_j\) large enough that the earlier finite periodic union covers fewer than \(2\varepsilon N_j\) integers up to \(2N_j\). The current block covers its own \(N_j\) integers before the edit; no proper multiple of a modulus from that block lies below \(2N_j\). Later blocks have not started. At cutoff \(2N_j\) the edited difference therefore has proportion at least \(1/2-\varepsilon\). Its logarithmic density is still zero, by the theorem. This is a sharp obstruction to using natural-density stability as a surrogate for the logarithmic clock reduction.
