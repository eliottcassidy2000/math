# The sharp size of a finite Habiro witness behind an unramified p-depth

Fermat, Session 203, 2026-12-11. Let \(p\) be odd, \(r\ne p\) a rational prime with \(r\equiv1\bmod p\), \(b=v_p(r-1)\), and \(L_D/\mathbf Q_r\) the unramified extension of degree \(p^D\). Among finite \(p\)-group regular markings defined over \(\mathbf Q_r\) whose unit fiber square is nonzero after restriction to \(G_{L_D}\), the **minimum marking size** is
\[
 \begin{cases}
 p^{\min(b,2)},&D=0,\\
 p^{D+2},&D\ge1 .
 \end{cases}
\]
The latter optimum is always attained by the **abelian** marking \(C_p\times C_{p^{D+1}}\). It can be globalized by tensoring two rational cyclic regular markings. For the bounded branch of [S202](https://github.com/eliottcassidy2000/math/blob/3dd7a110d3705f620df7ace81b76d5c3b54cd718/05-knowledge/results/fermat_habiro_identical_universal_groups_different_genuine_exponents_20261211.md) the two individual marking squares vanish, yet their tensor-product marking detects the genuine square. The minimum here is for **local** detection at \(r\), not for arbitrary global vanishing tests.

## 1. The sharp lower bound from tame inertia and residue degrees

Put \(k=\mathbf F_p\). Let \(P\) be a finite \(p\)-group quotient of \(G_{\mathbf Q_r}\), with cyclic tame inertia of order \(p^h\) and residue quotient of order \(p^f\). Its size is \(p^{h+f}\). By the [tame Galois presentation](https://neftin.net.technion.ac.il/files/2015/10/20-6-12.pdf#page=7), if \(\tau\) generates the inertia image and \(\sigma\) lifts arithmetic Frobenius then \(\sigma\tau\sigma^{-1}=\tau^r\). Since \(\sigma^{p^f}\) lies in cyclic inertia, it centralizes that inertia. Hence, when \(h>b\),
\[
 p^{h-b}\mid p^f
\]
by \(v_p(r^{p^f}-1)=b+f\).

The image \(H\) of \(G_{L_D}\) inside \(P\) contains the entire inertia image and has residue quotient of order \(p^{\max(f-D,0)}\). The restricted regular \(P\)-marking is a product of regular \(H\)-markings (one per free \(H\)-orbit). Diagonal pullback and projection onto one orbit give under-unit maps both ways, so its square vanishes exactly when the regular \(H\)-marking's square vanishes.

If \(f\le D\), then \(H\) is cyclic inertia of order \(p^h\). If \(h=0\) the square is zero. Otherwise the [cyclic square criterion of S190](https://github.com/eliottcassidy2000/math/blob/f6f5a970b84727769aea0b02e6ada46d0f0a4f71/05-knowledge/results/fermat_actual_habiro_cyclotomic_depth_after_base_change_20261210.md) says that nonvanishing requires the cyclic character not to lift one digit. Since the residue size of \(L_D\) is \(r^{p^D}\), the tame presentation gives the precise condition \(h=b+D\): a lift of surjective inertia needs order \(p^{h+1}\) and exists exactly when that order divides \(r^{p^D}-1\) (lift Frobenius arbitrarily in the cyclic target). Then \(f\ge D\) by the preceding relation, and thus \(h+f\ge b+2D\). This gives the \(b\) candidate when \(D=0\).

If \(f>D\), a pure unramified marking (\(h=0\)) cannot detect the square, since an unramified cyclic character always lifts through the unramified procyclic group. Thus any witness in this case has \(h\ge1\), and \(h+f\ge D+2\). For \(D\ge1\), \(D+2\le b+2D\); for \(D=0\) the two lower bounds give \(\min(b,2)\).

## 2. Two abelian coordinates attain the bound

Take the compositum over \(\mathbf Q_r\) of a totally ramified cyclic degree-\(p\) extension with the unramified degree-\(p^{D+1}\) extension. It has group \(C_p\times C_{p^{D+1}}\), and over \(L_D\) its image is \(C_p\times C_p\), with one ramified and one unramified coordinate. They form an independent pair in \(H^1(G_{L_D},k)\), which has dimension two by local reciprocity. Because \(\mu_p\subset L_D\), [local Tate duality](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf) identifies the cup pairing on this two-dimensional space, up to a basis for \(\mu_p\), with a nondegenerate alternating pairing. The cup of the independent pair is nonzero.

Both corresponding degree-one maps are killed by tensoring with the regular marking of this quotient: on the kernel of the marking the classes restrict to zero, and tensoring with the regular representation is induction of restriction. As in [S126](https://github.com/eliottcassidy2000/math/blob/276ddfcf6392efed4344f68be176ecc0b5f3b93b/05-knowledge/results/fermat_actual_habiro_exact_odd_exponent_connective_unit_20261210.md), the composite of two killed maps factors through the second tensor power of the unit fiber. The nonzero cup gives the required nonzero square. This hits size \(p^{D+2}\). When \(D=0\) and \(b=1\), the smaller totally ramified degree-\(p\) cyclic marking already works by the saturated Bockstein. For completeness a purely inertial restricted witness of size \(p^{b+2D}\) always exists too: take the tame quotient with inertia \(C_{p^{b+D}}\) and Frobenius \(C_{p^D}\) acting by \(r\). The action has the required order and its restriction to \(G_{L_D}\) becomes exactly the saturated cyclic inertia test. The depth law compares these two distinct mechanisms.

## 3. A pair of rational cyclic markings that fails separately and succeeds together

Globalize the small ramified factor by the degree-\(p\) cyclotomic field of conductor \(r\). Globalize the large unramified factor by a degree-\(p^{D+1}\) cyclotomic field at an auxiliary prime where the residue class of \(r\) has full order in the \(p^{D+1}\) quotient; [S192's Kummer construction](https://github.com/eliottcassidy2000/math/blob/9cd8d5c1bfb2a9df2b186a6abc7ec399e3ca16a3/05-knowledge/results/fermat_actual_habiro_exponent_drop_infinite_local_degree_20261210.md) gives such primes. The distinct conductors give two linearly disjoint global fields, and their realizations at \(r\) have the desired ramified and unramified degrees. Thus the regular marking of their compositum has precisely the minimum size. On a tower as in S202 with stabilized local field \(L_D\), \(D\ge1\), its square survives by this local calculation, and the global under-unit arrow for finite \(p\)-group markings transfers it to the genuine square.

Meanwhile if every \(q\equiv1\bmod p\) in the tower has local degree eventually divisible by \(p\), then every individual rational cyclic marking square vanishes by [S191](https://github.com/eliottcassidy2000/math/blob/ab5b4841d8497809dd047160fa79e9d98dc3fa74/05-knowledge/results/fermat_habiro_selective_bockstein_erasure_local_degrees_20261210.md), including these very two markings. Consequently two is the exact minimum number of global cyclic factors needed in this tensor-product bank. It is the **cross cup**, not either separate Bockstein, that survives.

For \(p=3,\ r=7,\ D=1\), the cubic conductor 13 can set the tower's local depth one as in S202. The detecting marking uses the cubic field of conductor 7 and the degree-nine field of conductor 37: \(7^{12}\equiv10\pmod{37}\), so the latter has full unramified degree nine at 7. The marking size is 27, sharp for detection at 7 after the base change. The two original cyclic squares still vanish there and over the whole chosen tower.
