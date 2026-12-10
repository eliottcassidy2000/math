# Isolating a Legendre chart at the fixed integral level 32

December 10, 2026. For \(r\) Legendre Möbius charts with distinct unordered puncture triples, the joint geometric \(2\)-adic image contains the product of the principal level-\(32\) subgroups of \(\mathrm{SL}_2(\mathbf Z_2)\). The same inclusion holds with all endpoint square signs held fixed (in the geometric kernel of those signs). The level is independent of the number of charts, even if every pair of punctures belongs to many charts and no chart has a private puncture. This gives a constructive form of the product openness needed for the seminar's growing trace-residue detector. It does not assert that 32 is optimal.

All triples have distinct points in characteristic different from two; over a finite field work over its algebraic closure for the geometric image. The local computation is integral, not just in the Zariski closure.

## Isolate a triple by a commutator, even at shared punctures

Choose tame pro-2 inertia generators at the punctures. In one chart, the three images have the shape \(\pm(I+2N_i)\), where \(N_i\) is primitive rank-one nilpotent over \(\mathbf Z_2\). Their kernel lines reduce to the three different lines in \(\mathbf F_2^2\). At a non-puncture of this chart the image is identity. These are the classical integral Legendre inertia matrices (see [Stix, Lemmas 16 and 19](https://www.math.uni-frankfurt.de/~stix/research/preprints/STIX-birSCoverQthmAB20140227.pdf)); the same pro-2 inertia description in odd characteristic follows by prime-to-characteristic specialization of the three-pointed projective line. Möbius pullback permutes the labels, and changing the path of an inertia generator conjugates by monodromy trivial mod 2, preserving the three reduced lines.

For a chosen chart with punctures \(a,b,c\), form \(G_c=[[I_a,I_b],I_c]\) in the joint group, using \([A,B]=ABA^{-1}B^{-1}\). It is trivial in every other factor: that factor misses at least one of \(a,b,c\). In the chosen chart choose a \(\mathbf Z_2\)-basis of the primitive kernel lines at \(a,b\), possible because their reductions are independent. Put \(E=e_{12},F=e_{21},H=\operatorname{diag}(1,-1)\). Ignoring central signs, the three inertia matrices then have the form
\[
 A=I+2uE,\quad B=I+2vF,\quad C=I+2P,\qquad u,v\in\mathbf Z_2^\times ,
\]
with \(P^2=0,\ \bar P=I+\bar E+\bar F\) over \(\mathbf F_2\).

Write \([A,B]=I+X\). Direct multiplication yields
\[
 X\equiv4uvH+8(-u^2vE+uv^2F)\pmod {16}.
\]
On conjugating by \(C\), the difference is
\[
 X-CXC^{-1}=2[X,P]+4PXP.
\]
In this expression the unknown part of \(X\bmod16\) makes no contribution mod 32. The \(4PXP\) term is zero mod 32 because \(\bar H=I,\bar P^2=0\). The \(8(-u^2vE+uv^2F)\) part also gives zero mod 32, since \([\bar E,\bar P]=[\bar F,\bar P]=I\). Finally \([H,P]/2\) reduces to \(E+F\). Since \([I+X,C]-I=(X-CXC^{-1})(I+CXC^{-1})^{-1}\), we obtain
\[
 G_c\equiv I+16(\bar P+I)\pmod{32}.
\]
Cyclically permuting the role of the last puncture gives all three leading vectors \(I+\bar N_i\); any two are independent. In the original frame they span a two-dimensional subspace not containing \(I\): in the displayed basis they are \(I+E,I+F,E+F\).

Now commute the isolated \(G_c\) with \(I_a\). Its displacement at level 32 is \([\bar P+I,\bar E]=I\), since the central sign again cancels. The support is still just the chosen chart. Squaring the preceding two independent level-16 elements gives their same leading vectors at level 32. Thus three isolated elements span \(\mathfrak{sl}_2(\mathbf F_2)\) at level \(32\bmod64\). For \(k\ge2\), squaring maps \(I+2^kY\) to \(I+2^{k+1}Y\bmod 2^{k+2}\); hence the three elements, their powers, and successive approximation generate the whole principal level-32 kernel in that factor. The image is closed. Do this for each factor and multiply the isolated subgroups. All the initial words are commutators, so their images in every abelian sign register are trivial; the same is true of the whole subgroup obtained by closure. Holding a fixed deeper torsion mark at level \(2^b\) merely replaces 32 by \(2^{\max(5,b)}\).

As a finite check on the local arithmetic, all 32,768 combinations of odd \(u,v,w,c,d\bmod16\) were evaluated mod 64 with \(P=w\left(\begin{smallmatrix}-cd&c^2\\-d^2&cd\end{smallmatrix}\right)\). The triple word always gives \(I+16(E+F)\bmod32\); its extra commutator with \(A\) always gives \(33I\bmod64\). The proof uses arbitrary \(2\)-adic lifts.

## A direct trace-residue count

Here is a uniform count that avoids requiring the torsion detector to isolate a single matrix. Work in a compatible fixed-depth coset containing the product \(K_b^r\), with \(b\ge5\) fixed and \(K_b\) the principal level-\(2^b\) subgroup. In a factor the arithmetic matrices have determinant \(p\); the top-left entry \(A\) is odd (the \(2\)-torsion is rational). Start with a representative of a compatible trace residue at level \(2^m\). If both off-diagonals \(B,C\) vanish mod \(2^b\), replace them by \(2^b,BC/2^b\). This preserves the trace, determinant, and level-\(2^b\) coset. Otherwise swap the roles of the two off-diagonals in what follows if necessary, so \(v=v_2(B)\le b\).

In the patch of the original coset freeze \(A,B\) to the adjusted representative mod \(2^{2b+1}\) and \(C\) mod \(2^{b+1}\). Then
\[
 \operatorname{tr}=A+(p+BC)/A
\]
is uniform in the representative's trace class modulo \(2^{b+1+v}\) as \(C\) varies at fixed \(A,B\): multiplication by \(B/A\) has exactly valuation \(v\). The fixed congruences on \(A,B\) ensure that the starting trace class mod \(2^{b+1+v}\) stays the same throughout the patch. This patch has a fixed positive fraction of coset size, independently of \(p,m\); one may see it by counting the independent entries \(A,B,C\), with the remaining entry determined by the determinant. Counting the product patch gives \(\rho\gg_{b,r}2^{-rm}\) for every compatible trace vector, even ones first represented by near-scalars. The bound also holds at the finitely many shallower levels by adjusting the constant.

The [growing-detector estimate](paley_legendre_growing_torsion_trace_independence_20261210.md) uses \(\eta=\sqrt{|H|/(\rho p)}\) with \(|H|\ll_r2^{3rm}\). Combined with the unconditional level-32 inclusion, this gives the depth \(m\le(1/(4r)-\epsilon)\log_2 p\) for every compatible trace record in any fixed family of distinct unordered Möbius charts, with fixed-depth torsion and sign marks. Repeated orderings still give only the signed repetition of one chart. This is finite/geometric monodromy, not an absolute arithmetic descent claim.
