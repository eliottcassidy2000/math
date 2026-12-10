# A degree-p base change can erase any selected finite bank of Habiro witnesses

Fix an odd prime \(p\), let \(k=\mathbf F_p\), and use the genuine arithmetic Habiro algebra \(A\) from [Scholze's analytic affine](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). In the [cyclic-witness threshold](fermat_actual_habiro_cyclotomic_depth_after_base_change_20261210.md), the unit-fiber square for a regular cyclic marking was identified, under a canonical one-dimensional summand up to units, with the Bockstein of its character. This gives a separate exact test for a **fixed** finite bank of markings.

**Theorem.** Let \(\chi:G_\mathbf Q\to\mathbf Z/p^a\) be any continuous character. For a rational prime \(q\ne p\) let \(p^{h_q}\) be the order of the image of its inertia. The square of its cyclic regular marking survives restriction to \(G_K\), for a finite number field \(K\), exactly when there is at least one \(q\) with
\[
    h_q=v_p(q-1)>0
\]
and at least one place \(w\mid q\) of \(K\) with \(p\nmid[K_w:\mathbf Q_q]\). In particular a prime conductor \(q\) of exact depth \(v_p(q-1)\) is erased if and only if **every** local degree over \(q\) is divisible by \(p\).

For any finite bank of such prime conductors, one degree-\(p\) number field can erase an arbitrary selected subset and keep every other member of the bank. If the erased subset is nonempty, degree \(p\) is minimal. The field can be chosen with no nontrivial cyclotomic \(\mathbf Z_p\)-layer. This is independent of the depths of the conductors. It does not erase the square of \(A\) itself, which the earlier theorem shows survives every finite number-field restriction.

## 1. The support of one Bockstein over the rationals

Write \(\beta_a(\chi)\) for the obstruction in \(H^2(G_\mathbf Q,k)\) to lifting \(\chi\) to \(\mathbf Z/p^{a+1}\). At \(q\ne p\), the wild pro-\(q\) group contributes nothing to a cyclic \(p\)-power character. In the tame relation, Frobenius raises inertia to the \(q\)-th power. If \(h_q>0\), every lift of the inertia value to the next cyclic group has order \(p^{h_q+1}\); a lift is therefore possible exactly when \(p^{h_q+1}\mid q-1\), as one can then choose a lifted tame inertia value and any lift of the Frobenius value. If \(h_q=0\) an unramified lift always exists. This gives precisely the displayed saturated support. At the real place there is no positive-degree odd-primary class. At \(p\), local duality gives \(H^2(G_{\mathbf Q_p},k)=H^0(G_{\mathbf Q_p},\mu_p)^\vee=0\), since \(\mu_p\) is not rational there for odd \(p\).

For completeness the global detection used here is [the Brauer–Hasse–Noether local exact sequence and local invariant](https://www.jmilne.org/math/CourseNotes/CFT.pdf). For any number field \(K\), localization on \(H^2(G_K,k)\) is injective: first restrict to \(K(\mu_p)\), which has prime-to-\(p\) degree so restriction is injective by corestriction, then identify \(k\) with \(\mu_p\) and use Brauer–Hasse–Noether. At a supporting rational prime \(q\), already \(k\simeq\mu_p\) over \(\mathbf Q_q\). Under this identification a nonzero local value is a Brauer class of exact order \(p\), and local restriction multiplies its invariant by \([K_w:\mathbf Q_q]\). Thus its restriction is nonzero exactly when that degree is prime to \(p\). At nonsupporting primes restriction cannot create a class. The exact square/Bockstein equivalence proves the theorem.

## 2. Direct-sum picture: no cancellation across distinct conductors

Choose a generator for each one-dimensional local group \(H^2(G_{\mathbf Q_q},k)\) at \(q\equiv1\bmod p\). Localization gives an isomorphism
\[
 H^2(G_\mathbf Q,k)\ \simeq\ \bigoplus_{q\equiv1\bmod p} k.
\]
Indeed any continuous cochain class factors through a finite quotient and localizes to zero outside finitely many primes, since unramified decomposition factors through the procyclic quotient of cohomological dimension one. Local injectivity globally was proved above, and the prime-conductor Bocksteins of exact depths give a nonzero vector supported at each individual coordinate, proving surjectivity. The local groups at all other places vanish.

Therefore the restriction kernel over \(K\) is the direct sum of those coordinate lines whose rational prime has every local degree over it divisible by \(p\). No linear combination can cancel a nonzero surviving value at a different prime. For a finite-dimensional bank inside this direct sum, the exact surviving rank is the rank of its coordinate projection onto the primes not erased. This is a statement about the arithmetic Bocksteins that serve as Habiro witnesses, not the unknown cohomology of the ordinary analytic scalar section ring.

## 3. Optimal selective erasure

For each rational prime to be erased impose Eisenstein congruences on a monic polynomial of degree \(p\), including the nonzero constant term modulo \(q^2\). At each bank prime to be preserved require that the polynomial split into \(p\) distinct linear factors over the residue field, possible since \(q\equiv1\bmod p\) and hence \(q>p\). Chinese remaindering on coefficients realizes all these conditions. If no prime is to be erased, impose Eisenstein at an auxiliary prime outside the bank and away from \(p\). The resulting field has degree \(p\), total ramification at each erased prime and complete splitting at each preserved one, giving the required local degrees. Any erased nonzero class also forces \(p\mid[K:\mathbf Q]\), by restriction-corestriction or by summing the local degrees at that conductor, proving minimality. The field is ramified at a prime away from \(p\), hence cannot be the first cyclotomic \(\mathbf Z_p\)-layer.

For instance at \(p=3\), both 7 and 13 are depth-one prime conductors. The cubic field \(\mathbf Q(\sqrt[3]{14})\) erases the witness at 7 but keeps the witness at 13: it is Eisenstein at 7 and \(x^3-14\) splits into three distinct factors mod 13. The field \(\mathbf Q(\sqrt[3]{78})\) reverses the decision. The field \(\mathbf Q(\sqrt[3]{91})\) erases both, yet since none is the first cyclotomic layer, infinitely many other depth-one prime-conductor witnesses continue to detect the square. This separates erasing a finite bank from erasing an entire depth stratum.
