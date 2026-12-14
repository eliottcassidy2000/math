# Finite-state precision census for the signed Gilbreath endpoint functional

[Euler's all-precision recurrence](https://github.com/eliottcassidy2000/abstract-structures/commit/c30f1ac5c4e5ac613fdd2a92f8e2abff144b7acc) is the right way to propagate a negative excess through the actual merger. It has a subtlety at higher precision: right endpoints of **signed** differences are not the reflected left endpoints without an extra sign at every odd depth. The recurrence and Euler's reported eligible-position counts are correct; the reflected closed binomial coefficient as written there is not the coefficient of that recurrence. The corrected closed formula gives an efficient exact automaton for the entire census at any *fixed* precision, without constructing the difference triangle or enumerating its vertices.

## Single forward chart and its generating polynomial

Let \(Lx_j=x_j-x_{j+1}\) and let \(W_n\) be the difference of the two endpoint sums through the apex in this forward chart. For a row-vector coefficient polynomial, acting by \(L\) multiplies by \(1-z\). An endpoint difference in the row of length \(n-d\) is \(1-z^{n-1-d}\). Consequently
\[
W_n(z)=\sum_{d=0}^{n-1}(1-z)^d(1-z^{n-1-d})
=\frac{1-(1-z)^n}{z}
-\frac{(1-z)^n-z^n}{1-2z}.
\]
This also follows from \(W_n=1-z^{n-1}+(1-z)W_{n-1}\), \(W_1=0\). In particular \(W_2=[1,-1]\), and \(W_3=[2,-2,0]\). For \(0\le j<n\), algebra gives the useful shifted coefficient form
\[
W_n[j]=-[z^{j+1}]\frac{(1-z)^{n+1}}{1-2z}.
\]
Here the omitted \(z^{n+1}/(1-2z)\) begins only after the required coefficient range. Thus modulo \(2^h\), unlike a single binomial coefficient, the read depends on up to \(h\) preceding binomial entries with weights \(1,2,4,\ldots\). For example, setting \(m=n+1,\ r=j+1\), it is \( (-1)^{r+1}[\binom mr-2\binom m{r-1}+4\binom m{r-2}]\pmod8\). At merger modulus \(2^{h+1}\) this is exactly the coefficient precision needed for the factor \(2g_u\) in the recurrence.

## Finite digit-state census

Fix \(h\ge1\). For dyadic-minus-one width \(k=2^s-1\), the nonzero-weight test at precision \(h\) concerns exactly the coefficient positions
\[
1\le r<m<2^s
\quad\text{in}\quad [z^r]\frac{(1-z)^m}{1-2z}\pmod{2^h}.
\]
Put \(b=h-1\). In the ring \(R=\mathbb Z/2^h\), for every \(j\ge0\),
\[
(1-z)^{2^{j+b}}\equiv (1-z^{2^j})^{2^b}.
\]
Indeed \((1-z)^{2^h}\equiv(1-z^2)^{2^{h-1}}\pmod{2^h}\) by writing \((1-z)^2=(1-z^2)-2z(1-z)\); a binomial term indexed by \(i\ge1\) has valuation at least \(h-1-v_2(i)+i\ge h\). Raising and substituting gives the displayed iterates, including the ordinary binary case \(h=1\).

Write \(m=m_0+2^b m_1\), \(0\le m_0<2^b\), and let \(\epsilon_j\) be the bits of \(m_1\). The coefficient problem is
\[
[z^r]\,Q_{m_0}(z)\prod_{j\ge0} P(z^{2^j})^{\epsilon_j},
\quad
P(z)=(1-z)^{2^b},\quad
Q_{m_0}(z)=(1-z)^{m_0}\sum_{j=0}^{h-1}(2z)^j .
\]
Read \(r\) and \(m_1\) least significant bits first. For a current polynomial state \(Q\), a bit pair \((\rho,\epsilon)\) replaces it by the Cartier section \(\sum_i[z^{2i+\rho}]QP^\epsilon\,z^i\). After the bits, read its constant term. Every state has degree bounded by \(\max(2^b,2^b+h-2)\), independent of \(s\); every coefficient lives in the fixed finite ring \(R\). This gives an exact transfer matrix to count the states with nonzero final constant. There is no need for a comparator automaton: count all \(0\le m,r<2^s\), and subtract the simple boundary. For \(r\ge m\) the coefficient is exactly \(2^{r-m}\) over the integers, since the whole polynomial \((1-z)^m\) has entered the coefficient sum. At \(r=0\) and \(m>0\) it is exactly one. Subtract the nonzero positions from these disjoint cases. Small \(s<b\) is a finite initial case.

Thus for each fixed \(h\) the census is eventually governed by a fixed finite transfer matrix and has a rational generating function in \(s\). This is an **eligibility** census, not a lower bound for an adaptive orientation algorithm on actual prime inputs.

## Replay checks and the scale of the table

The [replay](https://github.com/eliottcassidy2000/math/tree/main/04-computation) uses explicit endpoint recurrences as an independent check at small widths. The first five precision columns are:

| width | mod \(2\) | mod \(4\) | mod \(8\) | mod \(16\) | mod \(32\) |
|---:|---:|---:|---:|---:|---:|
| 7 | 12 | 16 | 18 | 18 | 18 |
| 15 | 50 | 76 | 86 | 93 | 97 |
| 31 | 180 | 298 | 366 | 407 | 429 |
| 63 | 602 | 1066 | 1408 | 1645 | 1769 |

Here the modulus is on the **weight**, so the merger precision is one binary digit higher. The count remains practical at fixed precision even for large \(s\): for \(s=64,h=5\), the reachable transfer used 4,511 polynomial states at its largest step, although the nonzero count is \(1\,534\,744\,115\,220\,314\,453\,452\,081\,774\,557\,753\). Modulo two this recovers exactly \(3^s-2^{s+1}+1\). It does not assert that the marked gate values can all be read without evaluating their local parents.

**Archive draws.** [Marked Cartier sections](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac) supply the transformation that preserves the addressing bit. [Teichmüller-character-preserving covers](https://github.com/eliottcassidy2000/math/commit/acc2689291f81b026d60938520b4ffbe1d196922) distinguish a cover that preserves the observable from one that merely preserves a residue. [Tall Lucas certificates](https://github.com/eliottcassidy2000/math/commit/bf632ad9c310e8313a1aee73ff65d9e80913d80a) likewise separate eligibility from the actual optimal disclosure set. All three distinctions matter here; no boundary-height conclusion follows merely by raising the precision of the residue.


## Sharp asymptotic for every fixed precision

Write \(N_h(s)\) for the eligible-position count of the signed table modulo \(2^h\). For fixed \(h\ge2\),
\[
N_h(s)=\frac{3^s s^{h-1}}{9^{h-1}(h-1)!}+O_h(3^s s^{h-2}) .
\]
Thus each extra fixed bit adds one polynomial factor in \(s\), not a change of the exponential base \(3\). This is not a uniform formula when the requested precision grows with \(s\).

Indeed compare the signed coefficient with its latest binomial entry. Let \(B_h(s)\) count entries of ordinary Pascal rows \(0\le m<2^s\), \(0\le r\le m\), with valuation less than \(h\). A difference between the two nonzero eligibility tests can happen only if an earlier term \(2^j\binom m{r-j}\), \(1\le j<h\), is nonzero at that precision. Their union has size at most \(\sum_{j=1}^{h-1}B_{h-j}(s)\), and dropping the two boundary columns costs \(O(2^s)\). Consequently \(N_h=B_h+O_h(B_{h-1}+2^s)\). This comparison does not assume that adjacent binomial entries are independent or that a signed sum has the same valuation as its latest entry.

For Pascal, add the binary digits of \(r\) and \(m-r\), from initial carry zero to final carry zero. The generating function by the number of carries is the \(00\) entry of
\[
\begin{pmatrix}3&z\\1&3z\end{pmatrix}^{s}.
\]
By Kummer this is also the generating function by the valuation. Near \(z=0\) its simple larger eigenvalue is
\[
\lambda(z)=\tfrac12(3+3z+\sqrt{9-14z+9z^2})=3+z/3+O(z^2),
\]
with spectral-projector entry 1 at zero; the other eigenvalue vanishes at zero. Thus for any fixed \(j\ge1\) the coefficient of \(z^j\) is \(3^s(s/9)^j/j!+O_j(3^s s^{j-1})\). Summing through \(j=h-1\) gives the result; \(h=1\) gives the earlier exact binary count.

## One further exact formula and reproducible proof

At \(h=2\) the census is
\[
N_2(s)=\frac{(2s+19)3^s}{18}-3\cdot2^s+\frac52,\qquad s\ge1.
\]
The [replay](https://github.com/eliottcassidy2000/math/blob/78afc17943a2b194bd0c1f060e4af23533b8196d/04-computation/gilbreath_merger_precision_digit_automaton_20261214.js) proves this as a finite linear-recurrence certificate: the homogeneous mod-four automaton has twelve reachable states, with \(s-1\) homogeneous steps and then a fixed end functional. The untrimmed count is \(N_2(s)+3\cdot2^s-2\). The proposed untrimmed expression \((2s+19)3^s/18+1/2\) has a linear state of dimension three (a two-step Jordan block at 3 and a constant). The difference therefore obeys a homogeneous recurrence of order at most fifteen by Cayley–Hamilton on the direct sum. The replay checks its first fifteen values are zero, which proves the formula for all \(s\); it separately checks all five precision columns through \(s=10\) by the endpoint recurrence. A standalone asymptotic check is the leading coefficient \(1/9\) of \(s3^s\).
