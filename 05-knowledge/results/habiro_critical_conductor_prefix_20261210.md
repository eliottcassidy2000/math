# Exact sign-sampling laws for the critical conductor prefix

**Proved for the binary Habiro coefficient allocation problem.** The entire sign effect is controlled by one critical prefix of the bundles ordered by size, as [Weil independently showed in a parallel update](https://github.com/eliottcassidy2000/math/commit/b0b27881f4ad2315214ba2d11395447da1dcc3ec). Here an alternate prefix proof yields exact laws for a fixed negative-site budget or for independent, possibly nonuniform site signs. This is a statement about the best attainable rank once the signs are fixed, not about the rank of a generic reciprocity board or a geometric repair square.

Fix \(r\ge2\), counts \(m_i\ge1\) on the axes, and let \(o_i\) be the parity of the number of negative sites in bundle \(i\). In the order \(m_{(1)}\le\cdots\le m_{(r)}\), put
\[
 L_s=\binom{s}{2}-\sum_{i=1}^s m_{(i)},\qquad
 L=\max_{2\le s\le r}L_s .
\]
If \(L<0\), the optimal kernel dimension is zero for every sign pattern. Otherwise let \(s_*=\min\{s:L_s=L\}\) and let \(P\) be the set of those first \(s_*\) axes. This set does not depend on tie-breaking. The exact optimum is
\[
                   \boxed{\ \Delta=L+{\bf1}_{\#\{i\in P:o_i=1\}\le1}\ } .
\]
There is no need to re-sort when signs change. In a fixed allocation where the all-positive optimum is nonzero, two negative sites can obtain the only possible improvement if and only if they are in **different bundles of \(P\)**. Three or more negative sites outside \(P\) cannot replace either of those two odd bundle parities.

## 1. Why even and odd bundle counts reduce to one prefix

The [mixed-sign allocation formula](https://github.com/eliottcassidy2000/math/commit/0fcc0bf4ca71e24b54b8ab693105e4246c81930f) gives the optimum as
\[
  \max\bigl(0,\max_{|S|\ge2}
    \{\tbinom{|S|}2-\sum_{i\in S}m_i+
         {\bf1}_{\#\{i\in S:o_i=1\}\le1}\}\bigr).
\]
Its arithmetic input is that each axis-pair column ranges over every vector on its two site bundles with prescribed total parity \(o_io_j\), via independent cross-bundle Legendre bits. Adding a virtual root for odd colors and using [Rado's independent representatives theorem](https://doi.org/10.1093/qmath/os-13.1.83) gives sufficiency of the subset rank bound. We use that result; no new rooted-forest theorem is needed.

If \(L<0\), integrality makes every term nonpositive after the indicator. If \(L\ge0\), only sets with plain deficit \(L\) can affect whether the optimum is \(L\) or \(L+1\). For each such set of size \(s\), the size-\(s\) prefix necessarily attains \(L\): replacing any chosen bundle by a smaller one would otherwise give a larger plain deficit. Also \(s\ne2\), since two bundles have total at least two. For \(s<r\), maximality relative to \(s-1\) gives \(m_{(s)}\le s-1\), and maximality relative to \(s+1\) gives \(m_{(s+1)}\ge s\). Thus every internal maximizing size has a **strict** bundle-size jump at its upper boundary. Every maximizing set is a unique whole prefix (also true of the full set). Those prefixes are nested. Therefore every maximizing set is rooted exactly when the **smallest** is rooted; here rooted means having at least two odd bundles. This proves the boxed formula and shows why almost-maximal prefixes, even with different signs, do not affect the optimum.

For instance \(m=(1,1,1,100,100)\) has \(P\) equal to the three singleton bundles and \(L=0\). Make only the two large bundles odd and the optimal kernel is still one-dimensional. Make any two of the singleton bundles odd and it vanishes. The raw number of negative site signs or even of odd bundles cannot substitute for their locations.

## 2. Exact incidence of the one-rank improvement under sign sampling

Let \(N=\sum_i m_i\), and suppose \(L\ge0\). With a uniform \(h\)-element subset of negative sites, the probability of the one-rank improvement is
\[
 \frac{[z^h]\bigl(F(z,1)-F(z,0)-\partial_uF(z,0)\bigr)}
      {\binom Nh},\qquad
 F(z,u)=(1+z)^{N-\sum_{i\in P}m_i}
        \prod_{i\in P}\bigl(E_i(z)+uO_i(z)\bigr),
\]
where \(E_i(z)=((1+z)^{m_i}+(1-z)^{m_i})/2\) and \(O_i(z)=((1+z)^{m_i}-(1-z)^{m_i})/2\). The two subtractions remove zero and one odd bundle. The exterior factor counts signed sites that cannot change this optimum. In particular, with exactly two negatives the probability is
\(\sum_{i<j,\ i,j\in P}m_i m_j/\binom N2\). All these are laws for optimum over the Legendre choices **after** fixing the negative sites, not probabilities that the first arithmetic sample attains the optimum.

With independent sign choices and negative probability \(p_u\) at site \(u\), the odd-bundle events are independent and
\[
 q_i=\frac{1-\prod_{u\ {\rm in}\ i}(1-2p_u)}2 .
\]
The improvement probability is
\(1-\prod_{i\in P}(1-q_i)-\sum_{i\in P}q_i\prod_{j\in P\setminus\{i\}}(1-q_j)\).
In particular fair independent site signs give probability \(1-(s_*+1)2^{-s_*}\), regardless of the individual bundle sizes. A search with a fixed budget of negative sites must instead use the coefficient formula; independent bundle parity is false in that model. For example one negative site gives zero improvement, regardless of \(s_*\).

## Controls and archive route

The [exact replay](../../04-computation/experiments/habiro_critical_conductor_prefix_20261210.js) works from directed site bits, not the clique formula alone. It exhausts 3,500,936 boards within 780 sign/allocation settings, recovers the same optimum from rooted forests, and tests 131 fixed-budget generating-function coefficients. A separate 24,576 comparisons on larger count profiles test the prefix formula against all axis subsets. These checks are finite controls, not prerequisites for the proof.

The [positive rainbow-forest theorem](https://github.com/eliottcassidy2000/math/commit/70df25a2620399c37bd6bc4b053f38e8488b2214) and the two-negative Slack construction suggested asking which small prefix is actually repaired. The [effective-boundary archive](https://github.com/eliottcassidy2000/math/commit/c7395b27f2c224fa4ef246d380d72da50eee0ea6) suggested keeping sites that survive the rank change separate from the whole sign screen. The [integral exterior basis](https://github.com/eliottcassidy2000/math/commit/2cc2ce454a55476af94207a958e04faef7fdc6c3) suggested separating total parity from the transport between bundles. The [clone cover factorization](https://github.com/eliottcassidy2000/math/commit/f43ecc1c62668b4d2fa347238a49a0190042babc) suggested testing whether several extremal covers actually require separate certificates.
