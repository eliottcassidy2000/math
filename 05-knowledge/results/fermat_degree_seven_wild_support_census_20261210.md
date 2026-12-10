# The full degree-seven Frobenius support census

**Exact marked-pairing count.** Let \(q\) be any prime power, \(Q=q^7\), and for \(S\subseteq\mathbb Z/7\) consider the \(\mathbf F_q\)-linear maps \(\mathbf F_Q\to\mathbf F_Q\) of the form \(\sum_{i\in S}a_i X^{q^i}\). Write \(I(S)\) for the number that are invertible, and define the consecutive-support value
\[
 C_k=\sum_{j=0}^{7}{7\brack j}_q(-1)^j q^{\binom j2}Q^{\max(k-j,0)}.
\]
Put \(H=(Q-1)^2/(q-1)\) for even \(q\) and \(H=0\) for odd \(q\). Then all 128 supports obey
\[
 I(S)=
 \begin{cases}
 C_3-q^3 H,& |S|=3,\ S\text{ is not an arithmetic progression},\\
 C_4+q^6 H,& |S|=4,\ S^c\text{ is not an arithmetic progression},\\
 C_{|S|},&\text{otherwise}.
 \end{cases}
\]
This completes the degree-seven support input to the [two-pole wild-cutoff count](fermat_wild_cutoff_rank_fourier_dual_20261210.md). In odd characteristic the count depends only on cardinality. In characteristic two, the exceptional three-offset defect becomes a larger four-offset surplus under complementation. This counts labeled pairings, not ramified extensions or global fields.

## 1. The exceptional rank distribution

Shift of the support is precomposition with a Frobenius map, and negation is adjoint under the field trace, so both preserve rank. Among all 35 triples in a seven-cycle, 21 are arithmetic progressions (seven translates in each of three step classes up to sign), and the other 14 are the translates and reflections of \(\{0,1,3\}\). This last triple has no midpoint, so it is disjoint from the progression classes and its distinct translates and reflections exhaust the complement. Every progression has the [consecutive Moore rank statistics](fermat_wild_cutoff_rank_fourier_dual_20261210.md#2-arithmetic-runs-in-the-frobenius-circle), since any nonzero step generates the degree-seven Galois group.

The number of nonzero maps on \(\{0,1,3\}\) with a three-dimensional kernel is \(H\), the known [Santonastaso–Zullo maximum-kernel count, Corollary 7.1](https://arxiv.org/abs/2012.14861). A short composition calculation in this support also gives it directly. Normalize a candidate to \(F=X^{q^3}+aX^q+bX\). A three-dimensional kernel is equivalent to \(X^{q^7}-X=G\circ F\) for a monic linearized polynomial \(G\) of \(q\)-degree four: divide on the right by \(F\) and use the root bound to discard the remainder, or read the separable factors of the resulting identity. Comparing the top coefficients gives
\[
 G=X^{q^4}-a^{q^4}X^{q^2}-b^{q^4}X^q+a^{q^4+q^2}X .
\]
The three remaining conditions are
\[
 a^{q^4}b^{q^2}+b^{q^4}a^q=0,\qquad
 a^{q^4+q^2+1}=b^{q^4+q},\qquad
 a^{q^4+q^2}b=-1 .
\]
In particular \(a\ne0\) and the last equation fixes \(b\). Substitute that value: the first condition reduces to \(a^{q^8-q}=-1\), impossible in odd characteristic and automatic in characteristic two. In the latter case the middle condition reduces to \(a^{1+q+\cdots+q^6}=1\) since \(a^{q^7}=a\). There are \((Q-1)/(q-1)\) monic choices and \(Q-1\) nonzero scalar multiples of each. No nonzero map on the support has a larger kernel, by its \(q\)-degree.

Write \(Z_d\) for the number of maps with kernel dimension \(d\). The incidence moments \(\sum_d{d\brack j}_q Z_d\) at \(j=0,1,2\) are the same for a progression and a nonprogression triple: the columns of powers \(0,1\) already impose \(j\) independent conditions on any \(j\)-subspace, and the progression uses the same ordinary or generalized Moore calculation. The zero map is unchanged. Since only \(d=0,1,2,3\) can differ, the \(d=3\) count and these moments force the entire signed correction vector
\[
 (\Delta Z_0,\Delta Z_1,\Delta Z_2,\Delta Z_3)
  =H\bigl(-q^3,\ q(q^2+q+1),\ -(q^2+q+1),\ 1\bigr).
\]

## 2. The complementary correction

For a four-offset support the [complementary Fourier transform](fermat_wild_cutoff_rank_fourier_dual_20261210.md#1-fourier-duality-reads-the-missing-support) plugs in the kernel histogram of the negative of the missing triple. Let \(B=q^2+q+1\). Relative to a four-term progression (whose missing triple is a progression), the difference is
\[
 Q^{-3}H[-q^3 F_7(7)+qB F_7(6)-B F_7(5)+F_7(4)].
\]
Here \(F_7(r)=(-1)^r q^{21}\prod_{i=1}^{7-r}(q^i-1)\). Dividing out \(Q^3=q^{21}\) and using \(B(q-1)=q^3-1\), the bracket becomes
\[
 q^3+(q^3-1)\bigl(q+(q^2-1)+(q-1)(q^2-1)\bigr)=q^6,
\]
giving the claimed surplus. Every support of size at most two is a progression, and every support of size at least five is the complement of a progression of size at most two and is itself a progression (take consecutive positions in the same cyclic step). This covers every remaining case, including the empty and full spaces.

For \(q=2\) the four counts are \(693{,}928\) (progression triple), \(564{,}896\) (nonprogression triple), \(77{,}484{,}224\) (progression quadruple), and \(78{,}516{,}480\) (nonprogression missing triple). The [exact replay](../../04-computation/experiments/fermat_degree_seven_wild_support_census_20261210.js) enumerates both actual degree-seven triple rank distributions in \(\mathbf F_{128}\), including the zero map, and checks the complementary sums. Three archive transfers: the [cyclic Smith obstruction](https://github.com/eliottcassidy2000/math/commit/c3097b512353fa9c57f19e26788ee11eb8e3ca5e) suggests isolating the first possible rank defect; the [Laguerre observability theorem](https://github.com/eliottcassidy2000/math/commit/e6b45dca42fcc3909d13c50aabe02af30522d670) suggests using low-rank incidence moments to fill the unobserved histogram; the [adjacent-cut Collatz gap](collatz_pendulum_stability_gap_20261210.md) suggests certifying the exact change in the readout rather than merely showing that a defect exists.
