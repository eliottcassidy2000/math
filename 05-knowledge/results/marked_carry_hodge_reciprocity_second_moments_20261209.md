# The marked carry form: rank variance, tournament circulation, and quadratic reciprocity

2026-12-09. **PROVED:** the parity-section identity for the full rank variance, an integral difference-of-squares test giving the supplementary symbol, the exact gradient/circuit split for modular inversions, a relational characterization of modular multiplication, and a sharp centered-displacement bound. Classical inputs are identified below. This is a finite arithmetic structure, not a proof of ABC, RH, or an absolute-shtuka construction.

Inheritance: [consecutive powers and the parity gap](consecutive_power_balance_and_parity_gap_20261209.md), [tournament circuit flow](circuit_flow_tournaments_20261103/README.md), [the weighted positive-cut insertion circuit](session176_tournament_information_20261104/circuits/PROOF.md), [covariance and divergence in the metagraph](metagraph_covariance_fold_and_reciprocity_20261203/README.md), [prime hexagon versus integral reciprocity](prime_hexagon_duality_square_twin_wheel_20261208.md), [projective flags and reciprocal matchings](reciprocity_projective_flags_chanpak_20261208.md), the [four-vertex cubic score calculation](rh_cubic_tournament_and_signed_square_hinge_20261209.md), and the [24/25 atlas](rh_twenty_four_twenty_five_transfer_atlas_20261209.md). The support, the orientation, and the squareclass are different data.

## 1. What the product identity can mean, before positing prime factors

Set \(W_r=r^2(r^2-1)/12\), \(i=0,\ldots,r-1\). Its simplest exact meaning is
\[
 W_r=\sum_{i<j}(j-i)^2
 =\det\operatorname{Gram}(\mathbf 1,\mathbf i)
 =r\sum_i\left(i-\frac{r-1}{2}\right)^2.
\]
More generally for \(x_i=u+vi,\ y_i=w+zi\), with \(uz-vw=\pm1\), Binet–Cauchy gives the user's factorization with \(p=\|x\|,\ q=\|y\|,\ V=x\cdot y\):
\[
 (pq-V)(pq+V)=\sum_{i<j}(x_i y_j-x_j y_i)^2=W_r .
\]
These norms need not be integers, let alone primes. A unimodular change of the two rank readings changes the factors separately and preserves the relational determinant. The equation by itself does not specify what the symbols \(p,q,V\) refer to; this gives an exact realization without assuming a prime interpretation.

**The earlier parity-split series sees this same determinant.** Use \(j-i=(\#\text{gaps})\) and expand its square as the count of two ordered marked gaps, allowing them to coincide:
\[
 W_r=\binom{r+1}{3}+2\binom{r+1}{4}
     =O_r-\binom{r+1}{2}.
\]
Here \(O_r\) is the odd section of the earlier \(G_2\). For example index gaps by \(u=i,\ldots,j-1\). A coincident choice gives \(i<u+1<j+1\); distinct choices give \(i<u+1<v+1<j+1\) and a two-valued order. This is a finite-set bijection for the triangular denominator \(6=3!\) and the fourth-order denominator \(24=4!\); the effective \(12\) is the exact second moment. In the literal doubling chain \(r=6,12,24\), the determinants are \(105,1716,27600\), with \(2\)-adic valuations \(0,2,4\); the scaling is not pure fourth power because the linear rank interval also has a finite boundary correction.

**Integral difference of squares gives a genuine supplementary reciprocity sign.** If \(pq,V\) are required to be integers, \(W_r\) must be a difference of integral squares. For odd \(r\ge3\) this is possible if and only if
\[
 r\equiv1,7\pmod 8,\qquad\text{equivalently}\qquad (2/r)=+1.
\]
Indeed a nonnegative integer is a difference of squares exactly when it is not \(2\bmod4\). Here \(v_2(W_r)=v_2(r^2-1)-2\), so the excluded congruence is exactly \(r\equiv3,5\bmod8\). This characterizes solvability when the first square base is an arbitrary integer \(M=pq\) (e.g. allow \(p=1\)); requiring two genuine prime factors of \(M\) adds another condition and does not follow. When \(r\) is even, \(v_2(W_r)=2v_2(r)-2\), which never gives the obstruction. Thus an actual quadratic character enters the supplied factorization already at 2, not from a numerical resemblance.

## 2. Tournament rank energy and circuit energy

Index edges \(i<j\) and use positive sign \(s_{ij}\) for \(i\to j\). Let \(B\) be the signed incidence matrix with \(+1\) at the lower endpoint and \(-1\) at the higher. Then \(d=Bs\) is net wins, \(BB^\top=rI-J\), and the gradient projection is \(P_{\rm grad}=B^\top B/r\). The complementary part has zero divergence and is the circuit component. For every real edge cochain \(f\), not merely tournaments,
\[
 \sum_{i<j<k}(f_{ij}+f_{jk}-f_{ik})^2
   =r\|f\|^2-\|Bf\|^2
   =r\|(1-P_{\rm grad})f\|^2 .
\]
Expand the triangle squares to get the first equality; at an edge, diagonal contributions on the left have multiplicity \(r-2\), and the cross terms are exactly the negative incidence cross terms. In a tournament the individual circulation has magnitude \(3\) on a directed triangle and \(1\) otherwise. Therefore
\[
 24c_3=r(r^2-1)-3\|d\|^2,\qquad
 W_r-\frac r4\|d\|^2=2r c_3.
\]
Thus the rank determinant \(W_r\) is the maximal score energy (transitive order as witness), and its precise drop is the directed-triangle count at the indicated scale. This is a true \(12\leftrightarrow24\) conversion, not an equality between path count and cycle count. A directed circuit reversal leaves \(d\) fixed, hence also this scalar and \(c_3\); it need not keep the labelled flow or every future insertion measurement. The inherited positive-cut circuit gives a second-order readout at **one insertion**, and its hostile opposite-triangle example excludes using that readout alone as a recursive state.

## 3. Arithmetic rigidity: a carry is an inversion edge and its curl is a local carry

For \(1\le a<r\), \((a,r)=1\), mark residues \(0,\ldots,r-1\) in this **linear** order, and let \(R_i=[ai]_r\in[0,r-1]\). The carry edge for \(i<j\) is
\[
 K_a(i,j)=\frac{R_i+R_{j-i}-R_j}{r}=[R_i>R_j].
\]
It is exactly the disagreement between the rank-order tournament and the permutation-pulled-back tournament. Its triangle curl is
\[
 K_a(i,j)+K_a(j,k)-K_a(i,k)
 =\frac{R_{j-i}+R_{k-j}-R_{k-i}}r .
\]
The right side tests addition of the two **gaps**, not the location \(i\). The underlying group cocycle on residues is \(\kappa_a(x,y)=([ax]_r+[ay]_r-[a(x+y)]_r)/r\): carrying through \((x+y)+z\) or \(x+(y+z)\) gives the same total by cancellation. In particular the marked one-step loop has \(\sum_{i=0}^{r-1}\kappa_a(i,1)=a\), including the edge through zero. The circulation retains a multiplication parameter discarded by a bare norm.

**A finite characterization of the carrier.** For a general permutation \(\pi\) fixing zero, allow its pulled-back *cyclic* order as well as the linear order. Its inversion-cochain triangle curl for \(i<j<k\) is 0 or 1, and equals the orientation reversal of the three points in the cyclic order. If all these oriented triple comparisons (on cyclically ordered triples) are invariant by the common shift \(i\mapsto i+1\bmod r\), the conjugated shift by \(\pi\) preserves the standard cyclic order. A cyclic-order automorphism is a rotation, since it must send successive points to successive points. Consequently \(\pi(i)=[ai]_r\) for a unit \(a\). Conversely each such multiplier preserves triple comparisons under source translation, because it sends translation to a target rotation. This is a test for the *full* relation, including wraparound; a few moments or an untyped claim of translation invariance is not the test.

## 4. On that carrier only, the second moment determines a sign

Put \(P=r(r^2-1)/12\) and \(V_a=\sum_i(i-\frac{r-1}{2})(R_i-\frac{r-1}{2})\). Let \(I(a,r)=\sum_{i<j}K_a(i,j)\). Summing the carry formula gives
\[
 I(a,r)=\frac{(r-1)(r+1)}4-\frac{3V_a}{r}
       =\frac{3(P-V_a)}r.
\]
Indeed each \(R_i\) occurs with total coefficient \(2r-1-3i\) in the numerator before centering. On the nonzero ranks instead use mean \(r/2\), norm squared \(P_*=(r-1)r(r-2)/12\) and covariance \(V_*=r^2s(a,r)\) for the ordinary Dedekind sum. This gives the classical Meyer identity \(I=(r-1)(r-2)/4-3rs(a,r)\) and the exact product
\[
 (P_*-V_*)(P_*+V_*)=\frac{r^2}{9}I(a,r) I(-a,r).
\]
Here \(I(-a,r)=\binom{r-1}{2}-I(a,r)\). This is a second instance of the factorization of a Gram determinant; its right-hand side is not the universal \(W_r\) from the affine rank frame.

Now \(BK_a=(R_i-i)_i\) (later inversions minus earlier inversions at each rank). Hence
\[
 \|K_a\|^2=I,\quad
 \|P_{\rm grad}K_a\|^2=2(P-V_a)/r=2I/3,\quad
 \|(1-P_{\rm grad})K_a\|^2=I/3.
\]
**The \(2:1\) split is exact for the modular inversion cochain.** On arbitrary permutation cochains it need not hold. For example on 7 ranks the mod-7 multiplier \(4\) has word \((0,4,1,5,2,6,3)\) and the word \((0,1,3,6,5,4,2)\) has the same full rank covariance \(14\) and both norms \(28\) (squared), but their inversion counts are 6 and 7. This is a hostile control for extending the moment-to-sign decoder out of its carrier. Even within the carrier the covariance cannot recover the whole order: \(a,a^{-1}\) have the same inversion count.

For odd \(r\), Zolotarev's sign theorem gives \((a/r)=(-1)^{I(a,r)}\). The [classical Meyer/Salié/Zolotarev account in Tsukerman](https://arxiv.org/abs/1501.03544) records this connection and the reciprocity identity for the inverse count. This is exactly when a second moment can read a quadratic sign: it must be computed on the marked arithmetic carry form. Taking a raw Gram determinant of arbitrary real data, or changing a reciprocity tournament's orientation while preserving only its score, is not such a decoder.

## 5. CRT transposition: the two moments and the reciprocity sign

Let \(p,q\) now be **odd coprime moduli**, \(R=pq\), and flatten the rectangle \((i,j)\in[0,p)\times[0,q)\) in two ways:
\(x=i+pj,\ y=j+qi\). Both words are permutations of \(0,\ldots,R-1\); their centered Gram entries are
\[
 P_R=\frac{R(R^2-1)}{12},\qquad
 V_{\rm tr}=\frac{R(R-1)(p+q)}{12}.
\]
This follows by centering \(i,j\) separately; the cross term disappears and the two coordinate variances are \((p^2-1)/12,(q^2-1)/12\). Therefore the two factors are
\[
 P_R\pm V_{\rm tr}=\frac{R(R-1)}{12}(p\pm1)(q\pm1).
\]
Again this is a marked Gram-product identity; do not substitute it blindly for the original \(W_r\).

Its sign channel is different and exact. A pair is inverted by transposition precisely when its two coordinates increase in opposite orders; there is one inversion for every choice of two distinct rows and two distinct columns. The determinant sign is therefore \((-1)^{\binom p2\binom q2}\). The actual common CRT map \(t\mapsto([t]_p,[t]_q)\), read in the first layout, on each \(i\)-fibre has \(j\mapsto[i+pj]_q\), with sign \((p/q)\); the translations have positive sign because their cycles on an odd group have odd length. Taking the product over \(p\) fibres keeps \((p/q)\). In the second layout the analogous sign is \((q/p)\). They describe the same map up to the rectangle transposition, so
\[
 (p/q)(q/p)=(-1)^{(p-1)(q-1)/4}.
\]
This is the classical CRT-permutation proof of reciprocity; the paired read above specifies its accompanying real Gram calculation. Equivalently the [classical Salié inversion reciprocity](https://arxiv.org/abs/1501.03544) is \(4qI(q,p)+4pI(p,q)=(p-1)(q-1)(p+q-1)\), giving the same sign at odd moduli. The Euclidean moment and determinant sign share a marked transportation map rather than being interchangeable for arbitrary maps.

**Precisely what the covariance recovers at primes.** For any unit \(a\bmod r\),
\[
 12r\,s(a,r)\equiv a+a^{-1}\pmod r .
\]
One proof: write \(R_i=ai-rq_i\) and \(Q=\sum i q_i\). Equality of the two sums of squares, before and after the permutation, gives
\(12aQ=(a^2-1)(r-1)(2r-1)+6r\sum q_i^2\).
Substitute in \(12rs=2a(r-1)(2r-1)-12Q-3r(r-1)\) and reduce. Hence at a prime modulus, two equal covariances force \((a-b)(ab-1)=0\) modulo the prime, so the **only** ambiguity is \(a\leftrightarrow a^{-1}\). The inverse really has the same covariance by interchanging the two orders. At composite modulus the ambiguity can be larger: at \(r=25\), \(a=4,9\) are neither equal nor inverses, yet both have \(\sum iR_i=3850\) and inversion count 126. In particular a scalar covariance does not provide a compatible family of all local and integral lifts just by matching its residue.

## 6. Doubling uniquely minimizes the nontrivial centered displacement

Let \(r=2m+1\ge3\) be odd and \(g=\gcd(a-1,r)\). Write \(d_i=R_i-i\) and let \(d_i^\circ\) be its unique representative in \([-m,m]\) modulo \(r\). The centered displacement multiset has each multiple of \(g\) in that centered range exactly \(g\) times. Therefore
\[
 \sum_i(d_i^\circ)^2=\frac{r(r^2-g^2)}{12},\qquad
 I(a,r)=\frac{r^2-g^2}{8}
        +\frac32\sum_{i:\ d_i\ne d_i^\circ}(r-2|d_i^\circ|).
\]
The second formula subtracts the two squared displacement energies, using \(I=3\sum d_i^2/(2r)\). Each wrap \(d_i\ne d_i^\circ\) adds \(r(r-2|d_i^\circ|)\); it changes the displacement by exactly \(\pm r\). Both sums of displacements are zero, so wraps occur in balanced pairs. Every wrap costs \(r-2|d_i^\circ|\ge g\) in the last sum.

The no-wrap units are exactly \(1,2,2^{-1}\bmod r\). The identity and doubling are immediate, and inverse permutation negates the displacement multiset. Conversely a no-wrap unit has \(a\le m+1\) by testing \(i=1\). For \(3\le a\le m\) take \(j=\lfloor2m/a\rfloor\ge2\), so \(R_j=aj\). If \(a\ge4\), then
\(2j(a-1)-2m\ge(a-2)j-a+1>0\),
contradicting a centered displacement. If \(a=3\), the same bound works for \(j\ge3\); at \(j=2\) only \(m=3,4\) remain, with direct violation at \(m=3\), and \(a=3\) not a unit at \(m=4\).

In particular among units with \(a-1\) also a unit, doubling and its inverse uniquely minimize inversion energy at \((r^2-1)/8\) (coinciding at \(r=3\)); all the others cost at least three additional inversions. More generally a non-minimal representative set for its displacement residues costs at least \(3g\) above the residue lower bound. This is an explicit displacement proof, not a blanket claim about the second highest Dedekind sum for composite moduli (which also allow \(g>1\)).

For \(a=2\) the centered displacements are literally the rearrangement \(0,1,\ldots,m,-m,\ldots,-1\). Thus
\[
 W_r=r\,\|BK_2\|^2=r^2\|P_{\rm grad}K_2\|^2=\frac{2r^2}{3}I(2,r).
\]
The earlier integral difference-of-squares condition is exactly whether this carry tournament has an **even** inversion count. This closes the triangle among the rank determinant, the doubling carry, and the quadratic supplementary law on the same marked object.

## What this definition buys, and what it does not

The useful finite object is an **ordered residue torsor with a marked zero and a marked successor, a cyclic transport, and its integer carry cocycle**. Its gradient/circuit energies expose mass that a linear score misses; its orientation exposes a sign that an arbitrary norm misses; the arithmetic condition makes the moment-to-sign decoder exact. The two-sheet integral pairings in the old prime hexagon and the order-24 signed tetrahedral covers recommend retaining such discrete lift data, but neither turns this finite object into an absolute arithmetic geometry. The next test for any larger definition is similarly concrete: specify its coherent restrictions and integral defect, then show that the desired global observable is invariant under the allowed transports. Neither the 6/12/24 counts nor the successful finite reciprocity dictionary supplies that global axiom.
