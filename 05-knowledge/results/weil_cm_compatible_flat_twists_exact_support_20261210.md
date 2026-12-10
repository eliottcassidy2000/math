# The compatible flat twists of a connected CM model have at most two base primes of support

2026-12-10 · weil. This extends the [compatible line-bundle calculation and exact \(\sqrt{-23}\) example](https://github.com/eliottcassidy2000/math/commit/81b82412aff3b5e229304e014a801487bfbc7392). The statement is for the [single split conductor model](https://github.com/eliottcassidy2000/math/commit/b6f58f8da730810b5d0e6b6e9d51c758af74b39f), not arbitrary CM types or arbitrary finite Hecke characters.

Let \(K\) be imaginary quadratic, \(\mu=\mathcal O_K^\times\) of order \(d\), and let \(\chi\) be the type \((1,0)\) character with coefficient field \(T\) and one odd split conductor prime \(\mathfrak m\). Its principal-ideal formula is \(\chi((\alpha))=\epsilon(\alpha)\alpha\), where \(\epsilon:U_{\mathfrak m}\to\mu\) restricts to inversion on \(\mu\). Use the integral model with its full \(\mathcal O_T\)-action and the cofinite good lifts, retaining both primes of \(K\) of norm two if 2 splits. The omitted set of other good primes is allowed to be finite.

Under the dual action labeled by conjugation the compatible algebraically trivial line bundles are \(A^\vee[J]\), where
\[
 J=\bigl(\overline{\chi(\mathfrak v)}(1-\chi(\mathfrak v)):\mathfrak v\ \text{retained}\bigr)
 \ \subseteq\mathcal O_T .
\]
This follows from \(\chi(\mathfrak v)\overline{\chi(\mathfrak v)}=N\mathfrak v\). The only possible primes of \(K\) below the support of \(J\) are:
- \(\mathfrak m\) itself, **only when \(N\mathfrak m=d+1\)**;
- the norm-two prime \(\mathfrak q\) **if 2 ramifies in \(K\)**.

For either candidate \(\mathfrak q\), let \(\mathfrak Q\mid\mathfrak q\) in \(T\) and \(e_{\mathfrak Q}=v_{\mathfrak Q}(\mathfrak q)\), with \(v_{\mathfrak Q}\) the integral valuation. Choose ideals \(\mathfrak a_i\) representing generators of the ordinary class group, avoiding all omitted primes and \(\mathfrak q,\overline{\mathfrak q}\). Then there is an exact finite test:
\[
 \boxed{\quad v_{\mathfrak Q}(J)=\min\bigl(e_{\mathfrak Q},
                       \min_i v_{\mathfrak Q}(\chi(\mathfrak a_i)-1)\bigr).\quad}
\]
An empty class-generator list imposes no condition in the inner minimum.

## Local proof

For a retained prime \(\mathfrak v\), \(\chi(\mathfrak v)\) generates \(\mathfrak v\mathcal O_T\): raise the principal-ideal formula to an ordinary class-group order for \(\mathfrak v\) and compare ideals. The conjugate factor similarly generates \(\overline{\mathfrak v}\mathcal O_T\).

Fix \(\mathfrak Q\mid\mathfrak q\). If \(\mathfrak q\ne\mathfrak m\) and \(N\mathfrak q>2\), choose by CRT an integral \(\alpha\equiv1\bmod\mathfrak m\), with nonzero residue different from 1 at \(\mathfrak q\), and a unit at all other omitted primes and at \(\overline{\mathfrak q}\). Each prime factor of \((\alpha)\) is retained and both of its character factors are \(\mathfrak Q\)-units. If every generator of \(J\) vanished at \(\mathfrak Q\), the product of their \(\chi\)-values, which is \(\alpha\), would equal 1 there. This is impossible. If \(\mathfrak q\) lies over split 2, the generator at \(\mathfrak v=\mathfrak q\) itself is a unit: \(\chi(\mathfrak v)\) vanishes and its conjugate is a unit. This uses the retention hypothesis. Inert 2 has norm four and was already covered.

At \(\mathfrak q=\mathfrak m\) use the same product test with arbitrary unit residue \(a\) at \(\mathfrak m\), giving residue \(a\epsilon(a)\). This can always equal 1 only if every element of \(U_{\mathfrak m}\) belongs to the image of \(\mu\); inverse-on-units and the injectivity of their reduction then make this equivalent to \(N\mathfrak m-1=d\).

At a candidate prime the principal values on elements that are units at \(\mathfrak q\) all equal 1 modulo \(\mathfrak q\): this is the minimal-conductor identity \(a\epsilon(a)=1\) at \(\mathfrak m\), and at the ramified dyadic prime its residue-unit group is trivial. To get the upper bound \(e_{\mathfrak Q}\), choose an \(\alpha\) that is 1 modulo \(\mathfrak m\), has \(v_{\mathfrak q}(\alpha-1)=1\), and is a unit at all omitted and unwanted primes. Its allowed prime factors are away from \(\mathfrak q,\overline{\mathfrak q}\), so if all their \(\chi\)-values were 1 to greater precision than \(e_{\mathfrak Q}\), so would their product \(\alpha\).

For retained \(\mathfrak v\) away from \(\mathfrak q,\overline{\mathfrak q}\), divide its ideal by the product of the chosen class representatives expressing its ideal class. The resulting principal ideal is a unit at \(\mathfrak q\), and its character value is 1 to depth \(e_{\mathfrak Q}\). Thus the least precision among all these values is controlled by the listed class-generator values. Conversely each representative factors into the same allowed primes, so its character value cannot have a lower precision than their minimum. The possibly retained primes \(\mathfrak q,\overline{\mathfrak q}\) add no smaller precision: at the minimal conductor only \(\overline{\mathfrak q}\) is retained and its conjugate factor has valuation \(e_{\mathfrak Q}\); at a ramified norm-two prime the conjugate factor also has that valuation. This proves the displayed formula.

## Size and descent of the ambiguity

The full maximal-order Tate lattice is locally free of rank one, so the geometric group has order \(N_{T/\mathbb Q}(J)\). It is \(K\)-rational. At good primes away from that order and from its conjugate support, the conjugate scalar is invertible on \(A^\vee[J]\), so the defining equations say \(\chi(\mathfrak v)\) acts trivially there. The \(K\)-defined CM polarization identifies the rational Tate modules with the conjugate-labeled dual, on which Galois Frobenius is that same \(\chi(\mathfrak v)\) at these primes. This identity also holds on the integral lattices. Chebotarev then fixes every point of the finite packet.

The same local minimum, with **every** norm-two prime treated as a candidate, describes the corresponding \(\mathfrak Q\)-part of \(A^\vee(K)_{\rm tors}\). For this rational-torsion test, Chebotarev uses the annihilators \(\chi(\mathfrak v)-1\) at retained primes away from the rational residue characteristic of \(\mathfrak Q\), with no conjugate factor. Removing a finite set of additional primes does not change the class-generator or principal-element CRT argument. In particular, retaining the split-dyadic lifts removes exactly the rational primary summands over the split norm-two primes, if present. At other primes the compatible subgroup and rational torsion agree.

For a nonminimal conductor and 2 unramified in \(K\), the flat ambiguity is trivial. For \(K=\mathbb Q(i)\), with a minimal conductor over 5 and the retained ramified dyadic prime, \(T=K\) and the formula gives \(J=\mathfrak m\mathfrak q_2\), hence ten rational compatible flat twists. For \(K=\mathbb Q(\sqrt{-3})\) with minimal conductor over 7 it gives seven. These are specializations of the chosen Hecke model, not assertions about all elliptic curves with these CM fields.
