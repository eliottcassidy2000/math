# The Fermat Fourier transform preserves Boolean degree

**PROVED.** The additive Fourier change from the [marked carry equation](fermat-marked-cycles.md) to the [dual subtrace equation](fermat-marked-subtrace.md) preserves spatial algebraic degree exactly. On the trace side one must use the affine coordinate \(u=1/(t+t^{-1})\). There is an exact binary-mask formula for every coefficient. In particular

* a nonconstant invariant detecting the odd marks on the dual side still needs degree \(\gg k^{\log_{16}(4/3)}\), at least 20 when \(n\ge33\);
* the specified mark function \(e=b+b\circ D\) itself has degree **exactly \(k-3\)** for every \(n\ge3\), both on the original bits and after Fourier transformation.

The mark and a detecting invariant are different functions. Neither statement proves an invariant with odd pairing exists.

## All masks, including the empty one

Use \(k=2^n,\ q=2^k,\ P=q+1,\ n\ge3\). In the field \(K=\mathbb F_{q^2}\) choose a root \(\omega\) of order \(P\). This uses only \(P\mid q^2-1\). Write \(x=r-1\in[0,q)\) for the bits of the positive representative of a nonzero residue. For **any** \(K\)-valued function \(f(x)\), put \(Y(r)=f(r-1)\) for \(r\ne0\), \(Y(0)=0\). Use
\[
 \widehat Y(a)=\sum_{r\bmod P}Y(r)\omega^{ar},\qquad
 \lambda_a=(1+\omega^{-a})^{-1},\quad G(\lambda_a)=\widehat Y(a)
                  \quad(a\ne0).
\]
The \(\lambda_a\) are precisely the \(q\) points of the affine \(k\)-space \(\Lambda=\{\lambda:\lambda^q+\lambda=1\}\) over \(\mathbb F_2\). Indeed \(\omega^q=\omega^{-1}\), and the displayed points are distinct. The map \(f\mapsto G\) is a linear isomorphism since the omitted coefficient \(\widehat Y(0)=\sum_{a\ne0}\widehat Y(a)\) is forced by \(Y(0)=0\). Fourier inversion has scalar one in characteristic two.

Write \(c_j\) for the coefficient of the multilinear monomial using the set bits of \(j\) in \(x\), numbered from the least significant bit. For \(0\le s<q\),
\[
 \boxed{\displaystyle c_{q-1-s}=
       \sum_{\lambda\in\Lambda}G(\lambda)\lambda^s+
                       [s=q-1]\widehat Y(0).}                    \tag{1}
\]
In fact \(c_j=\sum_{x\subseteq_{\rm bit}j} f(x)\). A nonzero frequency \(a\), with \(t=\omega^{-a}\), contributes \(\widehat Y(a)t(1+t)^j\) by multiplying the binary choices \(1+t^{2^i}\). Now \((1+t)^{q-1}=t^{-1}\). The zero frequency contributes only to \(c_0\). This proves (1).

Measure algebraic degree in any affine binary coordinates, with zero and constants assigned degree zero. Then
\[
                            \deg f=\deg G .                    \tag{2}
\]
Indeed the functions \(\lambda^s\) with \(\operatorname{popcount}(s)\le j,\ 0\le s<q\) form a basis for degree at most \(j\). Each Frobenius power is affine, the number of functions is the dimension, and independence follows from ordinary polynomial interpolation. For \(0\le d<k\), (1) says \(\deg f\le d\) exactly when \(G\) pairs to zero with all functions of degree below \(k-d\). This is equivalent to \(\deg G\le d\). Products of total degree below \(k\) sum to zero on the cube. Conversely multiplying by the monomial complementary to a highest-degree monomial of \(G\) isolates its coefficient in the sum.

## The odd words and the trace-one coordinate

When \(Y(-r)=Y(r)\), the function \(f\) factors through the adjacent-XOR word \(E\) with the complemented seam, since its two lifts are complementary. Also \(G(\lambda+1)=G(\lambda)\), so write \(G(\lambda)=H(u)\) where
\[
         u=\lambda^2+\lambda=\frac1{\omega^a+\omega^{-a}},
          \qquad u\in\mathbb F_q,\quad \operatorname{Tr}_k u=1 .
\]
The trace telescopes to \(\lambda^q+\lambda=1\). Both quotient maps are affine two-to-one onto their respective \((k-1)\)-spaces, so the degrees in \(E\) and \(u\) are also equal to (2), by taking affine sections. For a binary \(Y\) invariant under doubling, \(H\) is binary and Frobenius invariant since \(\widehat Y(a)^2=\widehat Y(2a)=\widehat Y(a)\). Conversely a binary Frobenius-invariant \(H\) has this type of inverse.

The constant correction in (1) vanishes for sign-invariant \(Y\). The paired powers are \(P_s(u)=\lambda^s+(\lambda+1)^s\), with
\[
 P_0=0,\quad P_1=1,\quad
 P_{2j}=P_j^2,\qquad P_{2j+1}=P_{j+1}^2+uP_j^2 .
\]
For the odd recursion use \(\lambda^{2j+2}+u\lambda^{2j}=\lambda^{2j+1}\) and its companion. Thus \(c_{q-1-s}=\sum_{\operatorname{Tr}_k u=1}H(u)P_s(u)\) by a recursive binary read.

Under tripling, \(u_{3a}=R(u_a)\) with
\[
                              R(u)=\frac{u^3}{(1+u)^2}.
\]
Indeed \(t^3+t^{-3}=(t+t^{-1})^3+(t+t^{-1})\). Since \(k\) is even, \(1\) is outside the domain. Pullback by tripling therefore transfers to pullback by \(R^{-1}\) on the Fourier side. In particular (2) preserves degree for each time, with time reversed.

**Sparse consequence.** Use the [sparse-times notation and theorem](fermat-carry-invariants.md#sparse-times-for-every-nonconstant-boolean-observable). For any nonconstant binary \(H\) on the trace-one affine space, even without Frobenius invariance,
\[
           \max_{j\in\mathcal D_h}\deg(H\circ R^{v+j})\ge b_h
                         \qquad(v\ge0).                         \tag{3}
\]
Lift to \(G\), invert, and apply the sparse-times theorem to \(f\circ T^{-v-M}\) where \(M=\max\mathcal D_h\) and \(T\) is tripling in the \(x\) coordinate. The inverse Fourier image may be \(K\)-valued. A nonconstant binary coordinate in any field basis suffices, since its degree cannot exceed the degree of the original function. Use \(M-\mathcal D_h=\mathcal D_h\) and transfer back. The same result for the [affine Collatz branch](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times) follows by the signed rotation for \(4^{-j}\) on the physical side.

At \(n=33\), (3) uses offsets with set bits among \(0,4,\ldots,28\). In particular no nonconstant \(R\)-invariant detector on the trace-one space can have degree below twenty. The detecting condition transfers on rotation classes, as in the [subtrace calculation](fermat-marked-subtrace.md). The degree comparison uses the full functions before quotienting out rotations. Summing over all rotations would destroy the binary pairing.

## Exact degree of the mark itself

Write \(m=k/2,\ J=1+2^m\). The two disjoint sets of [marks](fermat-marked-cycles.md#states-one-step-and-the-two-sets-of-marks) consist of the classes of \(1+2^j\) and \(J(1+2^j)\) for \(2\le j\le k-2\). Each class is a signed rotation orbit of size \(2k\) on \(x\).

In the polynomial of any class indicator, a coefficient missing a set of bits is the parity of the orbit points whose missing bits are all zero. Missing zero or one bit gives an even count. Missing two bits with distance \(d\) gives parity \(d\bmod2\) on each class. To see this, view \(x\) as a word extended by \(x_{i+k}=1+x_i\). Pair the \(2k\) rotations into complementary pairs. The pair contributes one exactly when the two bits agree. The XOR of the \(k\) disagreement tests is \(d\bmod2\) by the \(d\) seam crossings, and \(k\) is even. Hence \(e\), supported on an even number of classes, has degree at most \(k-3\).

For the coefficient missing \(0,1,2\), a complementary pair contributes one exactly for three equal bits. Put \(E_i=x_i+x_{i-1}\) with the same seam rule. Thus each class contributes the parity of
\[
                   C(E)=\#\{i\bmod k:E_i=E_{i+1}=1\}.
\]
Indeed the numbers of \(00\) and \(11\) pairs have equal parity on an even circle. In the first set of marks \(E\) has support \(\{0,j,j+1\}\), so \(C(E)=1+[j=k-2]\), summing to an even number.

For the twin marks the full table is as follows. Positions are modulo \(k\).

| Index | Support of \(E\) | \(C(E)\) |
|---|---|---:|
| \(2\le j\le m-2\) | \(0,j,j+1,m,m+1,m+j,m+j+1\) | \(3+[j=2]+2[j=m-2]\) |
| \(j=m-1\) | \(m-1,m+1,k-1\) | \(0\) |
| \(j=m\) | \(m+1\) | \(0\) |
| \(j=m+d,\ 1\le d\le m-2\) | \(0,d,m,m+d,m+d+1\) | \(1+2[d=1]+[d=m-2]\) |

For \(j<m\), the input \(x\) has bits \(j,m,m+j\), so neighboring changes cancel at the exceptional endpoint. For \(j=m\) it is \(2^{m+1}-1\). For \(j=m+d\) it is \(2^{m+d}+(2^m-2^d)\). This proves the table directly. The first row totals \(3m-6\), and the last totals \(m+1\), so the twin total is odd. The coefficient missing \(0,1,2\) is therefore one. This proves the exact degree \(k-3\), which (2) transfers to the Fourier image of \(e\). A representative obtained by adding a temporal coboundary need not retain that degree.

## The pure subtrace representative drops exactly one degree

**PROVED.** Write \(I_a\) for the indicator of the rotation class of \(a\).
The [subtrace representative](fermat-marked-subtrace.md) uses \(b'=b+I_1+I_3\) and
\[
                       e'=b'+b'\circ D .
\]
The correction \(I_1+I_3\) sums to zero along any tripling cycle, since \(T[1]=[3]\). Its twin does too. Thus \(e,e'\) have the same pairing with every invariant. But
\[
                       \deg e'=k-4 .
\]
This holds also on the trace-one affine space for the corresponding pure subtrace Fourier read.

Count classes with binary multiplicity throughout. The indices for \(b'\) are now \(0\le j\le k-2\), using \(1+2^0=2\) for class \([1]\). Some classes can cancel their twins. Let \(Z\) be a formal cyclic shift, \(Z^k=1\), put \(\overline Z=Z^{-1}\), and represent each \(E\) by \(\sum_i E_i Z^i\). With
\[
     C=1+Z^m,\qquad W=1+Z,\qquad A=1+Z^m W
\]
the words are as follows.

| Class | Index | Word |
|---|---|---|
| first | all | \(1+Z^j W\) |
| twin | \(j=0\) | \(ZA\) |
| twin | \(1\le j<m\) | \(A+Z^j W C\) |
| twin | \(j=m\) | \(Z^{m+1}\) |
| twin | \(j=m+d,\ 1\le d\le m-2\) | \(C+Z^d A\) |

These are the preceding bit computations including the carry at \(j=0\). We claim
\[
                     \sum_{\rm classes}E\overline E=0 .        \tag{4}
\]
For the first row the sum is one, using \(W\sum_{j=0}^{k-2}Z^j=1+Z^{-1}\).
For the twins, temporarily extend \(A+Z^jWC\) to \(j=0\), where it gives \(Z\). The sum of the products through \(j=m-1\) is zero, since \(m\) is even, \(C^2=0\) and \(WC\sum_{j=0}^{m-1}Z^j=0\). Replacing that zeroth word by \(ZA\) adds \(C(Z+Z^{-1})\). The singleton at \(m\) adds one. The last row contributes
\[
            C\sum_{d=1}^{m-2}(Z^{d+1}+Z^{-d-1})=C(Z+Z^{-1}),
\]
using \(CA=CZ\) and \(CZ^m=C\). This proves (4).

All coefficients missing three bits vanish. Indeed rotate their indices to \(0,a,b\), extending words antiperiodically. For each class the test on the \(k\) complementary pairs is
\[
  \sum_{i=0}^{k-1}
  \left(1+\sum_{u=1}^a E_{i+u}\right)
  \left(1+\sum_{v=1}^b E_{i+v}\right).
\]
It asks for three equal bits. The constant and linear parts cancel across an even number of classes of odd words, and the quadratic parts vanish by (4). As before the coefficients missing fewer than three bits vanish too.

For the coefficient missing \(0,1,2,4\), four equal bits give the product
\((1+E_{i+1})(1+E_{i+2})(1+E_{i+3}+E_{i+4})\).
Only the cubic part survives summation. Thus count indices \(i\) with \(E_i=E_{i+1}=1\) and \(E_{i+2}\ne E_{i+3}\). For clarity, substitution of the displayed words gives the following nonzero counts. In each row only a consecutive pair of set exponents can start the test.

| Word family | Count one at | Count two at |
|---|---|---|
| first | \(1,k-3,k-2\) | none |
| twin, \(m\ge8\) | \(1,2,3,m+1,k-3,k-2\) | \(m-3,m-2\) |
| twin, \(m=4\) | none | \(1,2,5,6\) |

For example, in the first family the isolated seam bit either starts the triple at \(j=1\), or ends it following the adjacent pair at \(j=k-3,k-2\). In the middle twin range \(1\le j<m\), only \(j\le3\) or \(m-j\le3\) can put a third set exponent two or three sites after the start of an adjacent pair. In the final twin range possible nonzero counts require \(d\le3\) or \(m-d\le3\). Testing these endpoints yields the table, with \(m=4\) separated because the groups overlap. The total is odd, proving the degree.

## An exact dual threshold for the marked invariant

**PROVED.** Let \(X\) be the physical \(k\)-cube of input words and let \(\pi:X\to\mathcal X\) send a word to its signed rotation class. Write
\[
        (Lf)(C)=\bigoplus_{x\in C}f(x),\qquad C\in\mathcal X .
\]
The lift of \(Lf\) is a sum of the \(2k\) signed rotations of \(f\), so it cannot have larger degree. Write \(T\) for tripling on either set, \(U\) for its pullback on functions on \(\mathcal X\), and \(\Delta=1+U\). Then \(L\) intertwines the two pullbacks.

A coordinate face with \(d\) free bits has indicator of degree \(k-d\). Let \(B_d\) be the span on \(\mathcal X\) of \(L1_F\) over all such faces. Define \(\delta(e)\) as the least degree on \(X\) of a lifted \(T\)-invariant class function pairing to one with \(e\) **on the quotient**. Use \(+\infty\) if none exists. For every \(0\le d\le k\),
\[
        \boxed{\quad e\in B_d+\operatorname{im}\Delta
                          \quad\Longleftrightarrow\quad d\le\delta(e).\quad} \tag{5}
\]
Thus in the deficient case the largest possible number of free bits per face is exactly the least degree of a detecting invariant. The decomposition here is up to a temporal coboundary. Equivalently arbitrary translations in time of individual point indicators may be added in cancelling pairs along the same orbit. This qualification matters if one instead requires literal equality using only transported \(d\)-faces.

Indeed a class function \(Y\) annihilates \(B_d\) precisely when the lift \(Y\circ\pi\) sums to zero on every \(d\)-face, by the definition of \(L\). This says exactly that its degree is below \(d\), with only the zero function permitted when \(d=0\). The orthogonal complement of \(\operatorname{im}\Delta\) consists of the \(T\)-invariants. Taking orthogonal complements proves (5). The same argument applies to \(e'\), since it differs by a coboundary.

**Literal transported faces.** Define \(W_d\) as the span of \(L1_{T^j F}=U^{-j}L1_F\) over all faces with \(d\) free bits and all times \(j\ge0\). One has \(W_d\subseteq B_d+\operatorname{im}\Delta\). Its exact threshold is
\[
 \max\{d:e\in W_d\}
    =\min_{\langle e,Y\rangle=1}\ \max_{j\ge0}
                        \deg\big((U^jY)\circ\pi\big).            \tag{6}
\]
In fact annihilating \(W_d\) requires degree below \(d\) at every time, directly by the same face test. The minimization in (6) allows arbitrary class functions, not only invariants. In the presence of even cycles a time-varying low-degree subspace need not supply an invariant with the required pairing. Formula (5) is the invariant version.

### A uniform construction with sparse times

Take \(d=b_h\) as in (3). Choose one input from each of the \(2(k-3)\) marked classes and let \(w\) indicate this even set, so \(Lw=e\). The [full transported face span](fermat-carry-invariants.md#two-ranks-for-the-same-cube-faces) gives \(e\in W_d\) using just the times in \(\mathcal D_h\). There is also a bound on the number of **shifted corrections**. Within all even words on \(X\), quotient out the degree at most \(k-d\) functions, which are spanned by unshifted \(d\)-face indicators. Indeed every monomial of degree at most \(k-d\) indicates a larger face that partitions into such faces. The quotient has dimension
\[
                        B=\sum_{j=1}^{d-1}\binom{k}{j},
\]
since even parity removes precisely the top monomial. Thus at most \(B\) shifted faces \(T^{j_i}F_i\) suffice to leave a degree at most \(k-d\) remainder in \(w\). Apply \(L\), then replace each shifted face by its unshifted version. This produces a representative
\[
      e_{\rm low}=e+\sum_i(1+U^{-j_i})L1_{F_i},\qquad
           \deg(e_{\rm low}\circ\pi)\le k-d .
\]
Each correction telescopes along tripling, leaving every cycle sum unchanged. At \(n=33\) this gives degree at most \(k-20\) with only the 256 permitted offsets. The bound counts shifted corrections and does not bound the work of finding them. If the marks have odd sum on a cycle, no such reduction can erase that obstruction.

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_carry_fourier_degree.py`. At index 3 the [checker](../04-computation/experiments/fermat_carry_fourier_degree.py) tests all 65,536 pairs of a point basis function and a missing mask in (1), the degrees of the 256 monomial transforms in explicit affine coordinates, and the rational update on all 256 frequencies. At indices 3 through 12 it computes the two adjacent-bit counts from the actual representatives in all 16,308 marked classes. It also checks the complete cyclic autocorrelation cancellation and the four-site test on 16,348 class occurrences of the reduced mark.
