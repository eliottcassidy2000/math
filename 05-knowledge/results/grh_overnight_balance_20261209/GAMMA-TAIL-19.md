# A two-prime mesh pushes the direct cubic certificate through log 19

**Proved, without GRH.** For \(A=\zeta_{\mathbf Q(\sqrt[3]2)}/\zeta\), the full Weil form satisfies \(Q_A(f)\ge 10^{-3}\|f\|^2\) for test support of diameter at most \(\log19\). This improves the [log-thirteen certificate](GAMMA-TAIL-13.md) in the same research pass. The [230-cell outward replay](GAMMA-TAIL-19.js) requires no numerical eigenvalue assumptions and treats both prime shifts with their original signs.

## Active primes and exact mesh

Through aperture \(L=\log19\), the only nonzero Euler rows are first powers of 7 and 13, both with standard trace \(-1\). Cubes modulo 13 have residues \(0,1,5,8,12\); 2 is not among them. For \(5,11,17\) the cube map is bijective and the Frobenius is a transposition, while 2 and 3 are totally ramified and their ratio Euler factors cancel. Prime powers of 5 and above do not enter this aperture, and 19 itself contributes zero autocorrelation at the endpoint. Thus the prime term is \(c_7T_u+c_{13}T_v\), with \(u=\log7,\ v=\log13,\ c_p=\log(p)/\sqrt p\).

Since \(L<2u<2v\), both operators go only between the two outer strips \([0,d]\) and \([u,L]\), \(d=L-u\), and vanish on the middle. In the low strip set \(\delta=v-u\) and \(b=L-v=d-\delta\). Here \(0<b<\delta<d\). Make 30 equal cells on \([0,b]\), 20 on \([b,\delta]\), and 30 on \([\delta,d]\), whose mesh is the translate by \(\delta\) of the first 30 cells. Put the translated copy of this whole mesh on the high strip using \(u\), and use 70 equal cells in the middle. Then \(T_u\) pairs the two full outer meshes and \(T_v\) pairs exactly the low first 30 cells with the high last 30 cells. Both commute with the same cell projection; the biggest cell is less than \(0.014\). The reason this works while keeping both logs exact is that the two shifts can never be composed with the same sign inside the aperture. A legal two-step motion gives the single difference \(\delta\), not an independent uncontrolled drift.

## Gamma/tail and interval proof

Apply the proved primitive/Cauchy bound of the [one-prime note](GAMMA-TAIL-13.md) with \(M=12,\ h=0.014,\ \eta=0.001\). Thus use \(D_{12}>2.9874\), pay the low component by \((1+\eta)K_{12}\), and the high component by
\[
 (1+\eta^{-1})\frac{72h^2}{\pi^2}+\tfrac12(c_7+c_{13})
\]
below \(D_{12}\). The remaining high-space lower bound is certified above \(0.694\). Both square-root brackets and both gamma/conductor constants are checked by scaled integers. On the 230 cell constants subtract the proposed \(10^{-3}\) mass diagonal before verifying the interval \(LDL^{\mathsf T}\); its smallest pivot lower endpoint is greater than \(0.02233\) with unnormalized cell indicators. Therefore the desired normalized \(10^{-3}\) margin holds on the low space, as well as on the high one.

The local theorem is not a proof on growing apertures. At the next incoming clock an elementary exact invariant partition need not remain finite; the [signed resolvent](SIGNED-RESOLVENT.md) is an alternative that preserves the actual order and guards of translations instead of rounding their positions. A substantive next pass could try the third incoming trace at 19 with the signed resolvent, or use the convergence of gamma truncations to design bounds that depend on the arithmetic Euler cancellation rather than the brute finite count of active shifts.
