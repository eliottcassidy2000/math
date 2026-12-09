# The exact global wedge carries an ideal class

**Daily reconstruction, 9 December 2026.** The [ordered overlap theorem](../absolute_ordered_overlap_budget_20_41_42_20261209/README.md) finds common sections and the exact joint determinant *ideal*. Here we separate three targets: (i) one small nonzero global determinant, (ii) one determinant primitive at every finite prime, and (iii) a small product of norms of all the section factors. They are not interchangeable. This applies to actual primitive-contact lattices, not just unspecified congruence kernels.

Sources for standard ingredients: [Conrad on ideals and two generators](https://math.stanford.edu/~conrad/210BPage/handouts/math210b-dedekind-domains.pdf), [Conrad on Steinitz classes](https://kconrad.math.uconn.edu/blurbs/gradnumthy/relativeintandidealclasses.pdf), [Milne on ideal lattices and discriminants](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf), and [Kedlaya on the principal ideal theorem](https://kskedlaya.org/cft/sec_principal.html). Adjacent repo inputs: [primitive contact](PRIMITIVE_CONTACT.md), [unit gauges versus literal residues](KUMMER_FRAME.md), and the new [two-row tournament dictionary](../tournament_two_missing_rows_second_moment_compaction_20261209.md), where two perspectives only recover a missing entry if their pairing is retained. The number-field target here is motivated by the [Vojta statement archive](https://alpo.ge/statements_only.tar.gz); its statements are not used as theorems.

## Exact statement and a size bound for one wedge

Let \(R=\mathcal O_K\), \(d=[K:\mathbb Q]\), and let \(M\) be a full-rank projective common integral lattice of rank \(r\ge1\), e.g. the root intersection of all overlap lattices or the patched primitive-contact lattice of a point. Write \(\mathcal D=\bigwedge_R^r M=I\eta\) in a rational determinant frame \(\eta\). Each archimedean determinant norm on this line is \(\|z\eta\|_\sigma=c_\sigma|z|_\sigma\). If multiple chart measurements are required, we may take \(c_\sigma\) to be the maximum of their transported scales at that place. Write \(d_\sigma=1,2\) for real and complex places and put
\[
 B=\exp(-\widehat{\deg}\mathcal D)
   =\left(NI\prod_\sigma c_\sigma^{d_\sigma}\right)^{1/d}.
\]
Here the Arakelov degree is normalized by \(d\); fractional-ideal norms are defined multiplicatively. The following claims do not depend on \(\eta\):

1. **Every nonzero element of \(I\eta\) is one actual wedge** \(x_1\wedge\cdots\wedge x_r\) of common integral sections. Indeed Steinitz gives \(M\simeq R^{r-1}\oplus I\) and the induced determinant identification differs from the chosen one at most by a unit. Fix the first \(r-1\) basis sections, and vary the last through \(I\).
2. For \(w=\alpha\eta\ne0\) its extra finite determinant ideal after paying the specified lattice is \(J=(\alpha)I^{-1}\subset R\). Its archimedean geometric mean is exactly \(B\,N(J)^{1/d}\). As \(w\) ranges over nonzero global wedges, \(J\) ranges over **all integral ideals in the inverse Steinitz class**. In particular the exact best geometric mean is \(B\cdot m([I]^{-1})^{1/d}\), where \(m(c)\) is the least integral ideal norm in class \(c\). A single wedge pays every prime exactly iff \([I]=1\).
3. There is one nonzero decomposable common wedge with the explicit simultaneous bound
\[
 \max_\sigma\|w\|_\sigma
 \le B\left((2/\pi)^{r_2}\sqrt{|\Delta_K|}\right)^{1/d}.
\]
In the Minkowski embedding \(I\) has covolume \(2^{-r_2}\sqrt{|\Delta_K|}NI\). The product of intervals and disks \(c_\sigma|z_\sigma|\le t\) has volume \(2^{r_1}\pi^{r_2}t^d/\prod_\sigma c_\sigma^{d_\sigma}\). Minkowski's first theorem, then a limit from above for the closed body, gives the displayed constant. This applies to the **norm of the determinant line**, not to the product of norms of its chosen factors. It improves the universal discriminant contribution for this one task from the coefficient 1 in the two-vector product estimate to \(1/2\).

The distinction in (3) cannot be removed by rearranging the proof. Over \(\mathbb Q\), give the same root lattice \(R^2\) two chart norms from \(\mathrm{diag}(H,H^{-1})\) and \(\mathrm{diag}(H^{-1},H)\), using maximum norm on each chart. Both charts have determinant scale one. The primitive wedge can have determinant norm 1, but every nonzero integral section has simultaneous norm at least \(H\), so the product for two independent sections is at least \(H^2\). This example requires no nonprincipal ideal. A Stepanov step that intrinsically needs every individual factor short must still control the two chart bodies.

## Three marked sections cure the rank-two finite obstruction without changing fields

If \(I=(a,b)\) as an \(R\)-ideal, take the \(r-1\) common basis sections from the Steinitz splitting and two last sections with last entries \(a,b\). The two named \(r\)-fold minors generate \(I\eta\) exactly. Thus \(r+1\) sections suffice to preserve the entire primitive determinant **ideal**, and if it is nonprincipal then \(r+1\) is necessary (only one maximal minor exists on \(r\) sections). In rank two these are the two wedges sharing one common section; in rank three they fit in four sections with two shared directions. The exact reading is an ideal spanned by two marked minors, not the value of either minor or a count of comparisons. This conclusion does not bound the size of the two exact generators simultaneously.

On the other hand, if a single primitive wedge is required after a finite field extension \(L/K\) on a pulled-back lattice, principalization forces
\[
 \operatorname{ord}([I])\mid [L:K],
\]
by taking the ideal norm of the extended principal ideal. The Hilbert class field principalizes \(I\), so unramified base change can solve this finite obstruction without additional different; at a primitive contact it also creates no \(e-1\) debt. The degree of that cure is **not bounded even for quadratic bases**; see below. Under genuine ramified base change, first apply the [primitive-contact correction](PRIMITIVE_CONTACT.md). It subtracts the known local \(e-1\) lengths from the naive pullback, so the determinant ideal after correction, not the naive class, must be used; the norm-to-class divisibility applies directly to raw pullback and to unramified base change. The size bound and decomposability apply to the newly corrected lattice as they stand.

## Sharpness on actual tame-coordinate contact lattices

Take large odd primes \(p\), and choose squarefree \(D\in[p^2,5p^2]\) with \(D\equiv1\pmod4\) and \(D\equiv-1\pmod p\). Such a \(D\) exists for all large \(p\): the CRT progression has \(p+O(1)\) candidates, and for each odd prime \(q\ne p\) at most the candidate count divided by \(q^2\) plus one are excluded. Sum up to \(\sqrt5p\); \(\sum_{q\ {\rm odd}}q^{-2}<1\) over odd primes, and the \(O(\pi(\sqrt5p))\) endpoint errors are \(o(p)\). No candidate is divisible by 2 or by \(p\). Put \(K=\mathbb Q(\sqrt{-D})\), \(R=\mathbb Z[\sqrt{-D}]\), and \(\mathfrak p=(p,\sqrt{-D}-1)\), an ideal of norm \(p\) distinct from its conjugate. In \(\mathfrak p\),
\[
 \min_{0\ne a+b\sqrt{-D}\in\mathfrak p}(a^2+Db^2)=p^2.
\]
For \(b\ne0\) this is at least \(D\ge p^2\); for \(b=0\) the nonzero integer \(a\) is a multiple of \(p\); and \(p\) attains equality. Hence the optimal excess ideal norm of a single wedge for determinant class \([\mathfrak p]\) is \(p\asymp\sqrt{|\Delta_K|}\). The same holds for the inverse class by conjugation. This precludes replacing \(1/2\) by a smaller universal coefficient of the normalized \(\log|\Delta_K|\) in (3), even with only one complex-place norm and no extra incompatible archimedean charts.

This ideal class actually occurs in the intended boundary construction. Let \(j=\operatorname{ord}([\mathfrak p])>1\) and choose \(x\) generating \(\mathfrak p^j\). For the smooth pair \((\mathbb A_R^2,\{u=0\})\), at the point \((x,0)\) the only boundary contact is at \(\mathfrak p\), of depth \(j\). The unmodified log lattice is \(xR\,\partial_u\oplus R\,\partial_v\); primitive contact gives \(\mathfrak p^{j-1}\partial_u\oplus R\,\partial_v\). Its determinant ideal is \((x/p)\overline{\mathfrak p}\). Multiplication by \(x/p\) cancels out of every excess ideal norm, giving the same sharp lower bound for this honest primitive-contact example.

For the unbounded extension-degree obstruction, instead fix \(p=3\) and let squarefree \(D\equiv5\pmod{12}\) tend to infinity (primes in that progression suffice). If \(\mathfrak p^k\) were principal with \(3^k<D\), its generator would have norm \(3^k\) and hence zero imaginary coefficient. A rational generator cannot give different valuations at \(\mathfrak p\) and \(\overline{\mathfrak p}\). Thus \(\operatorname{ord}([\mathfrak p])\ge\log_3D\), and the actual primitive-contact determinant just constructed has this same class order. No bounded-degree unramified extension, uniform over quadratic base fields, can make one primitive wedge possible.

## What this pays and what it does not

The determinant being an invertible module, rather than a scalar with prescribed literal residues, is forced by these examples. A prospective global construction must say whether it outputs one small determinant with a possibly nontrivial excess ideal, two jointly primitive minors, or individual short sections. This note constructs the first with an optimal general half-discriminant loss and the second at the finite places. It does **not** establish the needed relative-height estimate: on the intrinsic primitive-contact bundle, \(B\) already contains \(\exp(h_{K_X+D}-N^{(1)})\). Substituting Minkowski's bound for a true arithmetic comparison would be circular. Next falsifiable test: produce a reference-metric Stepánov transform into two minors with a proved archimedean saving relative to \(B\), or rule out the chosen transform even on the one-contact family above. Preserve the exact \(e-1\) correction before reading the class.

**Follow-up determinant metric.** [The controlled two-minor repair](../ternary_parent_signed_cofactor_shtuka_20261209/README.md#3-a-concrete-integral-improvement-for-the-absolute-comparison) fixes one Minkowski-small determinant, chooses the second by CRT, and reduces it modulo the first. This bounds both generator wedges by a fixed-field covering-radius factor without disturbing any prescribed finite primitive marks. The separate small-section problem for the factors of those wedges remains open.
