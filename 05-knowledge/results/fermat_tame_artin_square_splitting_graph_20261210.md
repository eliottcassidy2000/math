# The tame Artin square is a point-and-pair compatibility test

Fermat, 2026-12-10. Arithmetic Artin category, not a Habiro comparison.

Let \(k=\mathbf F_p\) for \(p\) odd, let \(K_0\) be a nonarchimedean local field of residue cardinality \(q\) prime to \(p\) with \(\mu_p\subset K_0\), and let \(T=\mathbf Z_p\rtimes\mathbf Z_p\) be its maximal pro-\(p\) quotient, with inertia \(a\) and Frobenius \(b\) and relation \(bab^{-1}=a^q\). Let \(X\) be a nonempty finite \(T\)-set. Write \(j_X\) for the tensor fiber of \(k\to k^X\) mapping to the unit, and \(T_x\) for a point stabilizer. Choose a nonzero \(\eta\in H^2(T,k)\) and let \(E\to T\) be its central extension by \(k\).

**Criterion.** The local arithmetic square \(j_X^{\otimes2}\) is **nonzero** exactly when there exist homomorphic sections \(s_x:T_x\to E\), one for each point, with both properties:

1. \(s_{gx}(ghg^{-1})=\widetilde g s_x(h)\widetilde g^{-1}\) for \(g\in T,h\in T_x\) (any lift \(\widetilde g\) works).
2. \(s_x|_{T_x\cap T_y}=s_y|_{T_x\cap T_y}\) for every pair of distinct points.

Thus if there is no fixed point, each vertex extension splits on its own by local duality and the index formula. It is *incompatibility* of those splittings that forces the Artin square to vanish. By the usual tame exact sequence, kernels of passage from the absolute Galois group to \(T\) have \(p\)-cohomological dimension zero here: remove wild inertia and prime-to-\(p\) tame inertia, and the remaining prime-to-\(p\) unramified factor acts trivially on the \(p\)-inertia since \(q\equiv1\bmod p\). Inflation therefore preserves the classes in the criterion.

## Proof

Put \(M=k[X]\), \(L=\ker(M\stackrel{\epsilon}{\to}k)\). Dualizing the unit cofiber identifies \(j_X^{\otimes2}\) with the cup-square of the augmentation extension \(c\in H^1(T,L)\). Its symmetric part is zero: for a cocycle representative \(c(g)\), the differential of \(g\mapsto c(g)\otimes c(g)\) is the negative sum of the tensor cup and its flip. We may test the exterior component in \(H^2(T,\bigwedge^2 L)\) since \(2\) is invertible.

Take the complete graph on \(X\) with oriented edge chains \(\bigwedge^2 M\) and incidence \(\partial(u\wedge v)=\epsilon(u)v-\epsilon(v)u\). The exact augmentation sequence
\[
0\longrightarrow\bigwedge^2 L\longrightarrow\bigwedge^2 M
 \stackrel{\partial}{\longrightarrow} M
 \stackrel{\epsilon}{\longrightarrow} k\longrightarrow0
\]
represents the exterior cup. Indeed, for a vertex vector \(v\) with \(\epsilon(v)=1\), put \(c(g)=gv-v\) and lift \(c(g)\) by \(v\wedge c(g)\). Its differential at \(g,h\) is \(c(g)\wedge g c(h)\).

Dualize. The hypercohomology exact sequence of the graph cochain complex \(C=[M^\vee\to(\bigwedge^2 M)^\vee]\) in degrees \(0,1\) contains
\[
 ((\bigwedge^2 L)^\vee)^T\ \longrightarrow\ H^2(T,k)
   \ \longrightarrow\ \mathbb H^2(T,C).
\]
The first map evaluates the exterior obstruction against the invariant linear functional. Local duality makes this pairing perfect and \(H^2(T,k)\) is one-dimensional. Hence the exterior obstruction is nonzero iff the image of \(\eta\) in \(\mathbb H^2(T,C)\) is zero.

To resolve the latter condition explicitly, represent \(\eta\) by a central extension cocycle. In the total complex for \(C\), killing its image means choosing a vertex-valued group \(1\)-cochain with the prescribed differential, such that its edge difference is a group coboundary. Shapiro on the vertices identifies the first condition with choosing a splitting on each representative stabilizer. On the edges, no element flips an edge because the permutation image is a \(p\)-group for odd \(p\). Shapiro there identifies the second condition, orbit by orbit, with the vanishing of the difference character on the edge stabilizer \(T_x\cap T_y\). Transporting the vertex splittings is exactly conjugacy by lifts in \(E\) (well-defined for different transporters because the representative splitting is a homomorphism and the kernel central). A character with trivial coefficients has no nonzero \(1\)-coboundaries, so the resulting requirement is equality, not a further quotient. This proves both directions.

This is a finite affine linear test. If there is a fixed point the square is zero. Otherwise choose one initial splitting per point orbit, and vary each by \(H^1(T_x,k)\), which has dimension two by the tame presentation for the corresponding local extension. Use one restriction equation in \(H^1(T_x\cap T_y,k)\) per edge orbit. Equivalently all equations can be checked in a finite quotient: take a common open normal subgroup in the intersection of the point-stabilizer Frattini subgroups, the kernels of the initial sections' central coordinates for a finite cocycle model, and the kernel of the finite model itself. For the tame group one may take the finite model to be a cup product of the inertia and unramified characters, by the perfect alternating pairing on \(H^1\). Continuous initial central coordinates factor through some finite quotient since they take finitely many values on compact open subgroups. The linear test retains the actual embeddings of intersections, not just their indices or the sizes of individual orbits.

## A sharp mixed-orbit example

Assume \(v_p(q-1)=1\). Let \(x,y:T\to k\) be the coordinate characters on inertia and Frobenius, respectively, and choose \(H_1=\ker x\), \(H_2=\ker(x+y)\). The separate transitive sets \(T/H_1,T/H_2\) each have arithmetic exponent three; their disjoint union has exponent two.

Here is the direct check. The Bockstein \(\beta x\) for \(\mathbf Z/p^2\to\mathbf Z/p\) is nonzero: a lift of \(x\) would send the tame relation to \((q-1)\widetilde x(a)=0\) in \(\mathbf Z/p^2\), impossible. The unramified \(y\) lifts to a character \(Y:T\to\mathbf Z/p^2\), so \(\beta(x+y)=\beta x\). Use the extension
\[
 E=\{(t,u):u\bmod p=x(t)\}\subset T\times\mathbf Z/p^2 .
\]
On \(H_1\) a conjugacy-equivariant splitting has coordinate \(0\); on \(H_2\) one has coordinate \(-Y\). These each solve all point-and-pair equations for their own orbit, since the stabilizers are normal. But on \(b^p\in H_1\cap H_2\) the two coordinates differ by \(p\). Any correction to either section that satisfies the within-orbit equations must be a \(T\)-invariant character of \(H_i\). The five-term sequence shows that each such character is the restriction of a character of \(T\): inflation \(H^2(T/H_i,k)\to H^2(T,k)\) is injective, since it takes the cyclic Bockstein generator to \(\beta x\). Restrictions of characters of \(T\) vanish on \(b^p\). No correction repairs the mismatch. Neither orbit has a fixed point, so their union has nonzero first obstruction and zero second obstruction. The upper bound three on the single-orbit exponent follows from \(p\)-cohomological dimension two.

This supplements Euler's equal-character theorem for elementary-abelian local images: a proof or counterexample beyond those images must compare actual pair compatibility, not simply classify each local transitive factor as good or bad. No assertion is made that general character twins are distinguished, or that this arithmetic class survives any Habiro realization.

References for the underlying local duality and tame one-relator background: [Colmez, Tate local duality, Thm. 5.1.1](https://webusers.imj-prg.fr/~pierre.colmez/tsinghua.pdf#page=99); [Labute, Classification of Demushkin Groups](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/classification-of-demushkin-groups/3045C3866BBC24C718D94C18F8F68E58). Euler's exponent-\(p\) extension and the covering-system discussion on the Slack research thread prompted the comparison between individual orbit tests and joint compatibility.
