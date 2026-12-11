# A universal odd-prime filter for finite Artin banks

[Nemenyi's Tate-cube calculation](https://github.com/eliottcassidy2000/math/blob/f3d00811df20c5fac63105d3a1e4148cf66a3737/05-knowledge/results/artin_tate_cube_finite_sieve_entanglement_mod_nine_20261211.md) isolates a rational cubic character span. The intersection mechanism generalizes to every odd prime \(p\) and to banks of rational bases. The key is not coprimality of the entire tower order: even a prime \(\ell>2\) dividing \(p-1\) cannot contribute an \(\ell\)-radical to this intersection. Its nontrivial cyclotomic conjugation rules it out.

Let \(E/\mathbf Q\) be Galois and contain \(F=\mathbf Q(\mu_p)\). Assume \(E/F\) is pro-\(p\), and that the maximal abelian-over-\(\mathbf Q\) subfield of \(E\) is \(\mathbf Q(\mu_{p^\infty})\). Let
\[
 L=\mathbf Q(\mu_n,t_i^{1/n}:1\le i\le k),\quad
 A=\begin{cases}
 \mathbf Q(\mu_n),&2\nmid n,\\
 \mathbf Q(\mu_n,\sqrt{t_i}:1\le i\le k),&2\mid n,
 \end{cases}
\]
where \(n\) is squarefree and the \(t_i\) are nonzero rationals. Write \(V\) for the span of the \(t_i\) in \(\mathbf Q^\times/\mathbf Q^{\times p}\), and \(R_E\) for the subgroup of rational classes with a \(p\)-th root in \(E\) (an \(\mathbf F_p\)-subspace). Then
\[
 E\cap L=
 \begin{cases}
 F\cap A,&p\nmid n,\\
 F\big(\sqrt[p]{V\cap R_E}\big),&p\mid n.
 \end{cases}
\]
In the first row \(F\cap A\) is either trivial or the unique quadratic subfield of \(F\). Thus deeper auxiliary digits in \(E\) are irrelevant once the \((V\cap R_E)\)-characters and the cyclotomic color have been read. This is unconditional, finite intersection theory, not a bound on the infinite Artin sieve.

## 1. Why other radicals disappear even without coprimality

Over \(A_0=\mathbf Q(\mu_n)\), \(L\) has abelian radical group \(N=\operatorname{Gal}(L/A_0)\) of exponent dividing \(n\). Its \(\ell\)-part \(N_\ell\) for each prime \(\ell\mid n\) is exactly the part acting only on the \(\ell\)-th roots: prime radicals generate by Bézout and their groups embed into the products of \(\mu_\ell\). In the full Galois group of \(L/\mathbf Q\), conjugation on \(N_\ell\) is scalar multiplication by the mod-\(\ell\) cyclotomic character. To check this, evaluate on each chosen \(\ell\)-th root of \(t_i\). The root is rational up to its conjugate factor in \(\mu_\ell\), fixed by \(N\), and only the multiplier is conjugated. Restriction onto \(\operatorname{Gal}(A_0/\mathbf Q)\) is surjective, so the scalar runs through all of \(\mathbf F_\ell^\times\).

Put \(I=E\cap L\) and \(G_I=\operatorname{Gal}(I/\mathbf Q)\). The image of \(\operatorname{Gal}(E/F)\) is a normal \(p\)-group \(P\); \(G_I/P\) is abelian. If \(\ell\ne p\), the image \(M_\ell\) of \(N_\ell\) injects into \(G_I/P\) because its order is prime to \(p\), so conjugation by \(G_I\) on \(M_\ell\) is trivial. If also \(\ell>2\), choose a cyclotomic multiplier \(u\ne1\). Conjugation must act on \(M_\ell\) by \(u\) as well, forcing \(M_\ell=0\). This removes all such radicals, regardless of which \(\ell\)'s divide \(|G_I|\). Only \(2\) and \(p\) survive the filter. In particular, \(I\subset A\) if \(p\nmid n\), and \(I\subset B=A(t_i^{1/p}:i)\) otherwise.

## 2. The cyclotomic intersection and the Kummer weights

Since \(A/\mathbf Q\) is abelian, \(E\cap A\subset\mathbf Q(\mu_{p^\infty})\). The absolute ramification index of \(A\) at \(p\) is prime to \(p\): that of \(\mathbf Q(\mu_n)\) divides \(p-1\), and adjoining all square roots has degree a power of two. So \(E\cap A\subset F\). If \(p\nmid n\), \(\mathbf Q(\mu_n)\) is unramified at \(p\); adjoining the quadratic bank is tame with elementary \(2\)-group inertia, which is cyclic and therefore of order at most two. As \(F/\mathbf Q\) is totally ramified at \(p\), this proves the first row and degree bound. More explicitly, its quadratic option occurs iff the square class of \(p^*=(-1)^{(p-1)/2}p\) is in the span of the \(t_i\) and the rational quadratic classes of \(\mathbf Q(\mu_n)\), by the quadratic character space of a compositum; omit the \(t_i\) from the span when \(n\) is odd.

Suppose \(p\mid n\). Then \(E\cap A=F\), and
\(\operatorname{Gal}(I/F)\cong\operatorname{Gal}(IA/A)\) is elementary abelian of exponent \(p\), because \(IA\subset B\). The Kummer space \(W\) for \(B/F\) here means the classes in \(F^\times/F^{\times p}\) whose \(p\)-th roots lie in \(B\), regardless of whether \(B/F\) itself is elementary abelian. Let \(W_A,W_I\) denote the analogous spaces for \(A,I\). By Kummer over \(A\), the image of \(W\) after base change is spanned by the images of the \(t_i\), so \(W=W_A+V\) with \(V\) identified with its image over \(F\). That identification is injective by the norm because \([F:\mathbf Q]=p-1\).

The group \(\operatorname{Gal}(F/\mathbf Q)\) acts trivially on \(V\), and by the nontrivial cyclotomic character on \(W_A\): Kummer Galois characters in an abelian extension have invariant domain under conjugation, while their values in \(\mu_p\) are transformed cyclotomically. Hence the sum is direct. The stable subspace \(W_I\) has zero intersection with \(W_A\) because \(I\cap A=F\). If an element of \(W_I\) had a nonzero \(W_A\)-component, applying \(\sigma-1\) for a cyclotomic multiplier other than 1 would give a nonzero vector in \(W_A\cap W_I\). Thus \(W_I\subset V\). Conversely the classes in \(V\cap R_E\) visibly yield roots in both \(E\) and \(B\), proving the second row.

## 3. What the bank captures

For instance, at \(p=3\) the tests of two bases can each be disjoint from the rational cubic span of the Tate cube, while their *joint* field is entangled. Choose \(v\) a nonzero rational class in that span and \(u\) outside the span. Then \(u\) and \(uv\) are separately outside, but together their field reads the class \(v\). This is distinct from the claim that each test separately becomes independent after conditioning on the shared mod-9 tuple.

For a Haar-measurable conjugacy-invariant cylinder \(C\) of \(G_E\), finite Chebotarev computes the density of complete splitting in \(L\) and \(C\) as \(\mu(C\cap\ker(G_E\to G_I))/[L:I]\) by counting the fiber product. Finite inclusion–exclusion gives all Boolean combinations, since any intersection of splitting tests is a bank of the same form after allowing individual squarefree exponents (or retaining only the relevant bases at each prime). The argument above works verbatim in that form with \(n\) the lcm of the requested exponents and \(V\) spanned only by bases whose requested exponent is divisible by \(p\). This separates the auxiliary tower intersection from the ordinary mutual Artin entanglement studied by [Lenstra, Moree and Stevenhagen](https://arxiv.org/abs/1112.4816). No infinite-tail estimate is asserted.
