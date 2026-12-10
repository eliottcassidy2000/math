# The Airy classification of four arbitrary odd cubics

December 10, 2026. The [equal-leading classification with a repeated pair](https://github.com/eliottcassidy2000/math/commit/96aa2781e9c79a92ec1fb5db25fe72c85a6ee90c) extends to four unrelated leading coefficients and slopes. For \(\sum_{i=1}^4(a_i x_i^3+b_i x_i)=N\), with fixed rational \(a_i\ne0\), call a slot pure when \(b_i=0\); otherwise its type is \(b_i^3/a_i\). Ignore finitely many primes (including \(p\le5\), coefficient denominators, vanishing leading or nonzero slope coefficients, and collisions of distinct types). Then the normalized local density is
\[
 s_p(N)=1+\frac{D_p}{p}\mathbf1_{p\mid N}
          +\frac1p\mathbf1_{\text{all pure},\ p^3\mid N}+O(p^{-3/2})
\]
uniformly in the positive integer target. The coefficient \(D_p\) is:

* No pure slots: 2 for four equal types, 1 for two equal pairs of different types, 0 otherwise. In particular four distinct types have no first-order bonus.
* An odd number of pure slots: 0.
* Two pure slots: 0 unless the two nonpure types agree and \(p\equiv1\bmod3\). In that case \(D_p=\chi(a_1/a_2)+\overline{\chi(a_1/a_2)}\), where \(a_1,a_2\) label the pure slots and \(\chi\) is either cubic character. This is 2 or **minus 1**.
* All pure: \(D_p=0\) at \(p\equiv2\bmod3\); at \(p\equiv1\bmod3\) it is
\[
  \sum_{|I|=2}\chi\left(\frac{\prod_{i\in I}a_i}{\prod_{j\notin I}a_j}\right).
\]

An affine constant in any input simply translates the target and hence the marked divisibility rail. The result concerns local densities, not an all-target representation theorem.

## Independence on the cube cover

In the prime-level Fourier formula partition the nonzero frequencies as \(c u^3\), using cube-coset representatives \(c\) and \(u\ne0\), again dividing by the size of the kernel of cubing. For each nonpure slot substitute \(y=ux\). Its Fourier sum becomes the cubic Airy trace for \(ca_i y^3+ c b_i u^2 y\), multiplied by \(-\sqrt p\) in weight-zero normalization. The rank-two cubic Airy sheaf has connected geometric group \(\mathrm{SL}_2\) for \(p>5\); see [Haessig–Rojas-León, section 2 and Theorem 2.1](https://personal.us.es/arojas/files/airy.pdf). Scaling the linear parameter and passing to the finite étale square cover of the punctured line preserve that connected group.

For clarity, apply the local Fourier transform description in section 3 of the same source on the square cover. The two stationary actions at infinity, modulo tame factors, are the Artin–Schreier characters with exponents \(+\kappa_i u^3,-\kappa_i u^3\). Indeed the two critical inputs are \(y=s_i u\) with \(s_i^2=-b_i/(3a_i)\); their action is \((2/3)c b_i s_i u^3\), so \(\kappa_i^2=-4c^2 b_i^3/(27a_i)\). The projective representation remembers the unordered pair of nonzero ratio characters with coefficients \(\pm2\kappa_i\). Distinct such cubic coefficients do not become equal as local Artin–Schreier characters, since the pole order 3 is prime to \(p\). Therefore distinct types do not become projectively isomorphic, even after a rank-one twist. Identical types coincide arithmetically by rescaling the input by the ratio of slopes.

The Goursat–Kolchin–Ribet criterion (in the product-of-trace-functions form of [Fouvry–Kowalski–Michel, Theorem 2.7](https://arxiv.org/abs/1405.2293)) gives geometric monodromy the product of the distinct \(\mathrm{SL}_2\)'s. Each arithmetic determinant after weight-zero normalization is trivial: it is geometrically constant, the trace at any \(u\ne0\) is real by oddness and nonzero, and purity forces the determinant to be 1 when a sum of two unit eigenvalues is real and nonzero. For nonvanishing, if the primitive prime Fourier sum vanished, cyclotomic irreducibility would make the cubic a permutation. But a nonzero-slope cubic has an off-diagonal collision on the conic \(x^2+xy+y^2=-b_i/a_i\), which has more than two points. Consequently arithmetic Frobenius acts trivially on the invariant contractions.

The target phase is the rank-one sheaf with exponent \(-cNu^3\), nontrivial geometrically unless \(N=0\bmod p\). The connected semisimple product has no nontrivial rank-one representation. Thus the trace formula and Deligne's bound give an \(O(\sqrt p)\) error in the sum of the normalized product per coset, and the only main term is constant, at zero target. Its multiplicity is the dimension of the product-invariant tensors: the single-factor multiplicities in powers 1,2,3,4 are respectively \(0,1,0,2\). Conductors remain bounded uniformly, including the target cubic twist (degree at most 3).

Pure slots are constant on a cube coset in this calculation. Their normalized values are zero at inert primes. At split primes they have the two cubic-character terms \(g_\chi\overline{\chi(ca_i)}+g_{\overline\chi}\chi(ca_i)\) with normalized Gauss sums of modulus 1 and \(g_\chi g_{\overline\chi}=1\). Coset averaging retains opposite pairs in a two-slot product and exactly two of each sign in a four-slot product. This gives the stated \(D_p\). Restoring the normalizations converts the trace error into \(O(p^{-3/2})\) in the density.

## Higher conductors

A nonpure complete sum at primitive conductor \(p^j\) has absolute value \(\le2p^{j/2}\) by the simple stationary points. A pure sum is \(p\) at \(j=2\), and has the exact size recursion \(S_j=p^2S_{j-3}\) at \(j\ge3\) from the zero input branch, so its normalized magnitude is at most \(2p^{-j/3}\). With \(m\le3\) pure slots the \(j=2\) term is \(O(p^{-2})\), and the remaining primitive conductor terms total \(O(\sum_{j\ge3}p^{-j(1-m/6)})=O(p^{-3/2})\). When every slot is pure the origin is the sole singular ball and restores \(p^{-1}s_p(N/p^3)\) precisely when \(p^3\mid N\), replacing the single residue contribution \(p^{-3}\) at zero. Iteration gives the uniform first-order term above.

## A pure cubic with both a growing maximum and a vanishing minimum

For \(x_1^3+x_2^3+x_3^3+2x_4^3\), the all-pure rule gives \(D_p=6\) when \(2\) is a cube at a split prime, \(-3\) at the other split primes, and \(0\) at inert primes. The three fixed Chebotarev densities for the splitting field of \(x^3-2\) are \(1/6,1/3,1/2\), respectively. On the identity class the local maximal first-order reward is \(7/p\); on the two three-cycles it is 0; on the transpositions it is \(1/p\). For the minimum only the three-cycles matter: impose \(p\mid N\) but \(p^3\nmid N\) for loss \(3/p\). Consequently for the product \(S_{>P}\) over sufficiently large primes, through height \(X\),
\[
  \max S_{>P}(N)\asymp_P(\log\log X)^{5/3},\qquad
  \min S_{>P}(N)\asymp_P(\log\log X)^{-1}.
\]
Indeed cap the absolute large-prime tail at \(p>\log X\) using the prime divisor budget and summable errors; apply Chebotarev Mertens to local envelopes through this cutoff. Conversely prescribe residues mod \(p^3\) through \(c\log X\) with small fixed \(c>0\) (unit, singly divisible, or cube-divisible as appropriate to the class). CRT gives an integer below \(X\), and the tail past this cutoff cannot alter the bounded-factor comparison. This example distinguishes the occurrence of a divisibility bias from its sign.
