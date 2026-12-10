# A finite relation module controls noncyclic wild chart descent

December 10, 2026. For a connected finite p-group étale cover of the explicit curved Habiro model, the upstairs Artin–Schreier–Witt characters have a finite, computable deck-dependent part and a free part of continuum rank. The quotient of deck-invariant characters by base pullback is H² of the deck group. At finite precision it sees a Schur multiplier contribution; over Z_p only the abelianization remains. Two nonlinear triangular covers of the same degree p⁴ have indistinguishable mod-p obstruction groups but different mod-p² and integral obstructions. This extends the [cyclic transfer calculation](fermat_habiro_cyclic_wild_witt_transfer_all_precisions_20261210.md); it does not identify any explicit model with the actual chart.

## 1. A finite deck presentation plus regular blocks

Write F for the maximal pro-p fundamental group of the base curved chart, free pro-p of continuum rank, and let F→G be the finite p-group quotient of the cover with kernel H. As in the cyclic calculation the maximal pro-p group of the upstairs chart is H, by a normal-core argument. The images of some d basis elements form a basis of the Frattini quotient of G and hence generate G. The other finitely many basis elements with nontrivial image can be multiplied by words in these d elements to make their images trivial. This invertible finite Nielsen change preserves the convergent basis. Call the selected images g_1,...,g_d.

For L_m=Z/p^m, form the finite Cayley graph on G with a directed edge from h to hg_i for every h and i. Its chain sequence over the integers is
\[
0\to M\to \mathbf Z[G]^d\xrightarrow{\partial}\mathbf Z[G]
\xrightarrow{\mathrm{aug}}\mathbf Z\to0,\qquad \partial(e_i)=g_i-1.
\]
Here M is the first homology of the graph, equivalently the abelianization of the ordinary free kernel for the selected generators. This is the usual [relation-module sequence](https://static.cambridge.org/content/id/urn%3Acambridge.org%3Aid%3Aarticle%3AS0024609398005165/resource/name/S002460939800516Xa.pdf). The p-power core argument identifies characters on its pro-p completion with finite p-primary characters. Each additional free-generator slot with trivial image adds a copy of the regular loop module, one loop at each vertex h. The finite-subset descriptions are compatible as in the cyclic result, so characters have finite support across the extra slots.

Reducing and dualizing this chain sequence is exact in the required places: each integer image and kernel is free abelian, so the short sequences split as abelian groups before coefficient reduction. It follows that
\[
H^1(H,L_m)\simeq \operatorname{coker}(\partial^*:
 (L_m[G])^\vee\to (L_m[G]^d)^\vee)\ \oplus\ L_m[G]^{(I)}
\]
with L_m-linear dual, contragredient deck action, and |I| continuum. In particular the first summand admits a matrix whose entries come directly from the edges of the finite Cayley graph, while the second summand cannot itself contribute any descent defect: its invariant diagonal is already in the pullback image.

## 2. Which information persists in deck-invariant descent?

Since F is free pro-p, H²(F,L_m)=0. The inflation–restriction sequence for 1→H→F→G→1 gives
\[
0\to\operatorname{Hom}(G,L_m)\to H^1(F,L_m)
\xrightarrow{\mathrm{res}}H^1(H,L_m)^G
\to H^2(G,L_m)\to0.
\]
Thus it is genuine group extensions of the deck group that can obstruct descent, not just a deficiency in how one chose the Cayley graph. The universal coefficient sequence for group homology separates the finite-precision obstruction into
\[
0\to\operatorname{Ext}^1_{\mathbf Z}(G_{\mathrm{ab}},L_m)
\to H^2(G,L_m)
\to\operatorname{Hom}(H_2(G,\mathbf Z),L_m)\to0 .
\]
The final term is the Schur multiplier contribution. Under reduction from sufficiently high precision its image in a fixed precision is zero: the (finite) multiplier has bounded exponent, so its images in sufficiently deep L_M are divisible by p^m. The Ext part has compatible reductions. More explicitly, pass to the limit in inflation–restriction: the restriction images have surjective reduction because the base free characters do, and the kernels are finite and Mittag–Leffler. The inverse limit of H²(G,L_m) is H²(G,Z_p) by the same finite-group argument in degree one. The sequence 0→Z_p→Q_p→Q_p/Z_p→0 and averaging over the finite group give
\[
H^2(G,\mathbf Z_p)\simeq\operatorname{Hom}(G_{\mathrm{ab}},\mathbf Q_p/\mathbf Z_p).
\]
Hence only the abelianization persists in the integral invariant obstruction, even when finite Witt coefficients record commutators.

## 3. Equal-degree triangular covers with different higher obstructions

For G=C_{p^a}×C_{p^b}, one can see the full finite-precision answer without a splitting theorem for the universal coefficient sequence. In a central extension by L_m, record the p^a-power of a lift of the first generator, the p^b-power of a lift of the second, and their commutator. The first two are defined modulo p^a L_m and p^b L_m respectively. The commutator is unchanged by lift choice and is killed by both powers. Conversely any allowed three values define the central extension by the usual class-two presentation: move all powers of the first generator before those of the second and reduce exponents; the commutator conditions ensure those reductions are consistent. Baer sum adds the three entries. Thus
\[
H^2(G,L_m)\cong L_m/p^a L_m\ \oplus\ L_m/p^b L_m\
 \oplus\ L_m[p^{\min(a,b)}].
\]
Take (a,b)=(3,1) and (2,2), both degree p⁴. Both obstructions at m=1 are (Z/p)^3. At m=2 they are respectively Z/p² plus two copies of Z/p, and three copies of Z/p². Integrally they are respectively Z/p³ plus Z/p, and two copies of Z/p².

These examples are realized by triangular chart covers, not just abstract quotients. Over k((s)) choose a j>1 prime to p and take the two Laurent Artin–Schreier–Witt characters of respective lengths a and b with first coordinates s^{-1} and s^{-j} and other coordinates zero. Their reductions mod p are independent by the pole-order Artin–Schreier test. Therefore the combined image is the whole product (it surjects onto the Frattini quotient). Each nonzero mod-p combination is ramified by its largest surviving pole order, which is prime to p. In particular there is no nontrivial unramified quotient of the combined p-extension, as such a quotient would have an unramified degree-p character. A uniformizer t now writes the Laurent inclusion as s=t^{p^4}V(t), V a unit, and the triangular comparison theorem base-changes it to the desired curved chart cover. Each target is again a curved chart and is connected. No count of sheets, or even the first obstruction group, can distinguish these two higher-precision behaviors.
