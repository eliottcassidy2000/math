# Erdős #25: averaged local width pays for crossing pools

**Proved, restricted.** The [laminar-pool theorem](erdos25_laminar_pool_capacity_erdos_20261210.md) extends to genuinely crossing cylinders. Local inclusion width may be unbounded, provided it has uniformly bounded **averages on the marked cylinders**, with a bounded sum of those pool budgets per rule. Its integrability follows automatically. The proof works without a global coloring into laminar families or a bound on the number of primes in a pool. It gives natural density equal to the finite-prefix Haar limit and a uniform linear cutoff estimate. It still assumes every compatible noncoprime pair shares its prime factors in one common marked pool. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## Statement

Use the notation of the laminar-pool theorem. The prime pools \(P_\lambda\) are disjoint. A marked rule \(i\) has projection \(B_{i,\lambda}\) with modulus its full \(P_\lambda\)-part \(d_{i,\lambda}>1\), and the common factors of any compatible noncoprime pair lie in a single pool marked by both. Instead of laminarity define \(\omega_\lambda(x)\) to be the supremum size of a finite antichain of **distinct** marked projected cylinders in pool \(\lambda\) that contain \(x\) (zero if none). It is measurable by countability. Assume
\[
 W_\lambda:=\sup_{B\ {\rm marked\ in}\ \lambda}
           \frac{\int_B\omega_\lambda\,d\mu_\lambda}{\mu_\lambda(B)},\qquad
 \sup_i\sum_{\lambda\ {\rm marked\ by}\ i}W_\lambda\le M<\infty.
\]
Only nonempty pools need be considered. The bound \(W_\lambda\ge1\) there also bounds the number marked by each rule. Integrability is automatic: \(U_\lambda:=\int\omega_\lambda\,d\mu_\lambda\le W_\lambda^2\). To see this, the maximal marked cylinders cover all marked cylinders (each modulus has only finitely many strict ancestors). For any finite collection of those maximal cylinders write \(N\) for its pointwise multiplicity. They form an antichain on each address, so \(N\le\omega_\lambda\). Hence
\[
 \big(\int N\big)^2\le\int N^2\le\int N\omega_\lambda\le W_\lambda\int N.
\]
Increasing the finite collection shows their total mass is at most \(W_\lambda\). Integrating the width using that maximal cover gives \(U_\lambda\le W_\lambda^2\).

If \(\beta\) is the Haar mass of the unrestricted union, then its activated hit fraction at **every** finite cutoff, in either normalized counting or harmonic measure, is at most \((2M+2)\beta\).

## 1. A dimension-free ownership energy estimate

Assign every actual hit at cutoff \(X\) to one rule. For one pool write \(c_B\) for the mass owned by rules projecting to \(B\), and \(F(x)=\sum_B(c_B/\mu(B))1_B(x)\). Each subtree has capacity
\[
 \sum_{D\subseteq B}c_D\le\mu(B),
\]
since all its owned integers are distinct, with clocks at least the modulus of \(B\). For harmonic measure use \(1/(a+td)\le1/(td)\), where \(0\le a<d\) and \(t\ge1\).

At any point of finite width, the finitely many positive summands of \(F\) can be partitioned into at most \(\omega_\lambda(x)\) chains by Dilworth's theorem. Cauchy–Schwarz between chains gives
\[
 F(x)^2 \le \omega_\lambda(x)\,
       \sum_{\substack{B,D\ \mathrm{comparable}\\ x\in B\cap D}}
       (c_B/\mu(B))(c_D/\mu(D)).
\]
If \(D\subseteq B\), integrating that term uses \(\int_D\omega_\lambda\le W_\lambda\mu(D)\), so
\[
 \int F^2 \le 2W_\lambda\sum_B\frac{c_B}{\mu(B)}\sum_{D\subseteq B}c_D
 \le2W_\lambda\sum_Bc_B.
\]
There is no global chain decomposition. The remaining first-owner variance argument is exactly as in the preceding theorem: the variable \(Z=\sum_i n_i c_i1_{C_i}\) has mean \(\alpha=\sum_i c_i\), diagonal variance at most \(\alpha\), and its compatible overlaps are bounded by pool energies because the cofactor moduli outside the witnessing pool are coprime. Thus \(\operatorname{Var}Z\le(1+2M)\alpha\). Cauchy–Schwarz on its support of measure at most \(\beta\) and \(\alpha\le1\) yield the asserted cutoff bound.

## 2. The greedy and stopping steps with crossings

Keep the same greedy rule: charge \(f_{i,\lambda}=(d_{i,\lambda}/n_i)1_{B_{i,\lambda}}\) on every marked pool and accept if all prior accepted-load averages on these cylinders are at most one. The accepted-family pair bound is unchanged, with at most \(M\) charges per rule. Divergent accepted reciprocal mass therefore gives density one.

If accepted reciprocal mass converges, let \(L_\lambda\) denote the final accepted load. For each pool the maximal projected cylinders assigned to its rejected rules need not be disjoint, but their multiplicity at \(x\) is at most \(\omega_\lambda(x)\). They exist because a projected modulus has only finitely many smaller divisors; each assigned cylinder is inside one of them. Each maximal rejected cylinder has average \(L_\lambda>1\). Thus the **sum** of their masses over all pools is at most
\[
 \sum_\lambda\int \omega_\lambda L_\lambda\,d\mu_\lambda
 \le \sum_{\text{accepted }i}\frac1{n_i}
       \sum_{\lambda\ {\rm marked\ by}\ i}W_\lambda
 <\infty.
\]
Assign each rejected rule to just one maximal cylinder containing its projection if there is a choice. Discarding all but finitely many maximal cylinders costs an arbitrarily small natural-density error: for each discarded cylinder the original activation pays for delayed membership in that cylinder, regardless of intersections with other discarded cylinders.

Inside one retained cylinder \(B_0\) of pool \(\lambda\), any compatible pair assigned there already shares a nontrivial divisor from that pool, so all common prime factors lie there. Conditioned on a common pool address, the cofactor events have nonpositive pair covariances: independence when coprime, disjointness otherwise. Pool stopping therefore only has to create enough total conditional weight on a finite collection of cells.

For a projected cell \(B\), let \(w(B)\) be the sum of the reciprocal cofactor moduli of its rules in this group, and stop at the maximal cells with \(\sum_{D\supseteq B}w(D)>H\). The sum of the Haar masses of these stops is at most \(U_\lambda\), by the same pointwise antichain bound. At any address, partition any finite selection of the nonstopped cells there into at most \(\omega_\lambda(x)\) chains. Each such chain contributes at most \(H\), since its smallest cell has not been stopped and its ancestor sum is at most \(H\). Integrating the resulting bound \(H\omega_\lambda(x)\) shows that the nonstopped rules have finite reciprocal sum. For each of finitely many retained stops, a finite ancestral witness family has conditional mean exceeding \(H\). Its conditional variance is at most its mean, so the Haar mass of the stop left uncovered by those witnesses is at most \(\mu(B)/H\). That bound also holds for its upper natural density after the witness activation, as it is a finite periodic event. Sum over retained stops, discard the remaining stops by their summable masses, and send \(H\to\infty\). This gives finite-prefix approximation of the retained group. Together with the summable accepted tail and the discarded maximal cylinders, it proves the claimed natural density for the full family.

## 3. An unbounded-width example

Use a single pool \(\{2,3\}\). For each \(m\ge1\) and \(1\le i\le m\), set
\[
 B_{m,i}=\{x:x\equiv2^m\bmod 2^{m+1+i},\quad x\equiv0\bmod 3^{m+1-i}\}.
\]
Different blocks lie in disjoint 2-adic roots \(v_2(x)=m\). Within block \(m\) the \(m\) cylinders form an antichain with a common intersection of positive measure. Thus the local width is unbounded, and there is no finite global laminar partition. Nevertheless for any one \(B_{m,i}\) its conditional mean width is
\[
 \sum_{j=1}^m\frac{\mu(B_{m,i}\cap B_{m,j})}{\mu(B_{m,i})}
 \le 1+\sum_{u\ge1}2^{-u}+\sum_{u\ge1}3^{-u}=\frac52.
\]
The integrable width bound follows by summing \(\sum_{m,i}\mu(B_{m,i})\le\sum_m m2^{-m-1}<\infty\). Attach distinct private primes to each cylinder, independent outside the pool, choosing a finite batch at each address large enough to contribute at least one to the reciprocal-modulus sum there. There is no difficulty making the total reciprocal sum divergent. The theorem still applies, despite arbitrarily wide actual intersections involving both shared primes. This is beyond a [uniform compatible-width assumption](https://github.com/eliottcassidy2000/math/commit/3e3b04b7dbaa435fb8d45b7c03d8d89505d4a899), not an arbitrary crossing result.
