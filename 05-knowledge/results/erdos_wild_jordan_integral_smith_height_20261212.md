# Integral height of a complementary Jordan pair in the wild twin chart

**Proved, for the fixed-representative odd-weight chart.** When the quotient lattice actually splits into two marked integral Jordan blocks, the cross-block digit operator has a smaller binomial Smith presentation. Its highest Smith valuation has an exact binary-carry formula at every nonzero separation. A rectangular hook-content product gives the full list once the separation valuation is large enough. These prices govern actual return digits in the linear range, and the entire sufficiently deep local image when the full derivative is rationally invertible. This is a finite integral chart, not an absolute shtuka or a statement about the unweighted sign palette.

This extends [Ramanujan's first-digit Jordan rank rule](ramanujan_wild_twin_jordan_pair_next_digit_rank_20261212.md). It also gives an explicit denominator height in the split-Jordan instances of [Kaczynski's Sylvester height test](kaczynski_wild_twin_riccati_height_and_three_cuff_obstruction_20261212.md). Rational Jordan form by itself is not enough; the actual integral blocks must be marked.

## 1. The small presentation and the largest exponent

Use the unramified DVR \(R\) with uniformizer 2, normalized \(v_2(2)=1\), allowing \(R=\mathbb Z_2\). Suppose two marked integral direct summands of the quotient by the balance vector have Jordan blocks of lengths \(r\le s\) and eigenvalues \(\alpha,\beta\in R\). Put \(\Delta=1-\alpha-\beta\), and write \(t=v_2(\Delta)\) when \(\Delta\ne0\). In cyclic coordinates the cross derivative is multiplication by
\[
 \Delta-x-y\quad\text{on }R[x,y]/(x^r,y^s).
\]
It is a cross summand of the alternating form space, not an exterior square of a single Jordan block. Consequently its cokernel is
\[
       R[x,y]/(x^r,y^s,\Delta-x-y)
       \simeq R[x]/(x^r,(\Delta-x)^s).
\]
Thus the full \(rs\)-coordinate operator is Smith-equivalent, up to unit factors, to the \(r\times r\) lower triangular matrix
\[
       M_{ij}=(-1)^{i-j}\binom{s}{i-j}\Delta^{s-i+j}
       \quad(0\le j\le i<r),
       \qquad M_{ij}=0\ (j>i).
\]
For complementary binary eigenvalues (\(t\ge1\)), the smaller matrix has exactly \(r\) nonunit factors and determinant of valuation \(rs\,t\). For \(\Delta=0\), the \(r\) factors are zero and the other \(rs-r\) factors are units, since \((-x)^s=0\) in \(R[x]/x^r\).

For nonzero \(\Delta\), call the largest Smith valuation \(\ell\). In the big coordinates the inverse is the finite nilpotent resolvent
\[
  (\Delta-x-y)^{-1}=\sum_{j=0}^{r+s-2}\Delta^{-j-1}(x+y)^j.
\]
The coefficient for a displacement by \(x^a y^b\) is exactly \(\binom{a+b}{a}\Delta^{-(a+b+1)}\); there are no competing powers at that displacement. All displacements occur, for example from the basis element 1. The least exponent that clears all denominators of the inverse is the largest Smith valuation. Hence
\[
 \boxed{\displaystyle \ell=\max_{0\le a<r,\ 0\le b<s}
      \bigl((a+b+1)t-v_2\binom{a+b}{a}\bigr).}
\]
The binomial valuation is the number of binary carries when adding \(a,b\). The same formula gives the height for \(BH-HD\) with an integral Jordan block on each side, replacing \(\Delta\) by the difference of their eigenvalues: one may flip the signs of the relevant shift by a diagonal basis of alternating signs. A zero exact difference instead leaves a singular operator.

## 2. Full Smith staircase beyond the minor threshold

Let \(C_0=1\). For \(1\le k\le r\), with \(m_k=r-k\), put
\[
 C_k=\det_{1\le i,j\le k}\binom{s}{m_k+i-j}
     =\prod_{j=0}^{k-1}
       \frac{(s+j)!\,j!}{(s-m_k+j)!\,(m_k+j)!}.
\]
This is the rectangular Schur value \(s_{(k^{m_k})}(1^s)\) by dual Jacobi–Trudi and the [hook-content formula](https://arxiv.org/abs/1508.04746). It is positive, including \(C_r=1\).

A minor in row set \(I\) and column set \(J\), each size \(k\), is a sign times the integer binomial minor times \(\Delta^{ks-\sum I+\sum J}\). The exponent is minimized uniquely by the last \(k\) rows and first \(k\) columns, giving \(k(s-r+k)\). Any other minor has exponent at least one higher and a nonnegative coefficient valuation if nonzero. It follows that for \(t\ge\max_k v_2(C_k)\) the \(r\) Smith valuations of the smaller matrix, in order, are exactly
\[
   \sigma_k=(s-r+2k-1)t+v_2(C_k)-v_2(C_{k-1})
   \qquad(1\le k\le r).
\]
This remains true in a tie at the threshold. In particular the largest is
\[
       (r+s-1)t-v_2\binom{r+s-2}{r-1}.
\]
The reduced binomial matrix or the minor formula still works at smaller \(t\), but the corner alone can fail. For \(r=2,s=4,t=1\) the valuations are \((4,4)\), not the corner prediction \((5,3)\). More generally in the two-row case the smaller exponent is \((s-1)t+\min(t,v_2(s))\), immediately from the least valuation of a matrix entry; the other is \(2st\) minus it.

## 3. What these Smith factors read in the actual wild chart

In the [fixed-representative model](hadamard_wild_twin_return_idempotent_descent_20261212.md), write \(F(T)=T-T^2\) on the integral lattice \(\mathcal L\) of self-adjoint \(T\)'s killing the balance vector. With fixed unimodular alternating form \(A\), a variation \(H\) is marked by the alternating form \(\Omega=AH\) on the quotient. The derivative in these coordinates is
\[
       \Omega\longmapsto \Omega-T^{\mathsf T}\Omega-\Omega T.
\]
An integral invariant splitting on the quotient therefore gives the claimed direct cross coordinate. The exact expansion is
\[
     F(T+2^aH)-F(T)=2^a\,DF_T(H)-2^{2a}H^2.
\]
So up to \(b\le a\) output digits after depth \(a\), the same linear Smith image is the actual affine image. If the residue field has size \(q\), the cross-block fraction of reachable \(b\)-digit reports in this range is \(q^{-\sum_k\min(b,\sigma_k)}\), with zero Smith factors counted as infinite exponents. The total index at large \(b\) for nonzero separation is \(q^{rs t}\), regardless of how the price is distributed over digits.

There is also an exact all-depth local conclusion if the **full** derivative is invertible over the fraction field. Let \(L=DF_T\) on \(\mathcal L\), and \(\ell_{\rm full}\) be its largest Smith valuation. If \(a>\ell_{\rm full}\), then
\[
                 F(T+2^a\mathcal L)=F(T)+2^a L(\mathcal L),
\]
with a bijection onto the displayed output coset. Indeed, for an output \(F(T)+2^a W\), with \(W\in L(\mathcal L)\), solve
\[
                H=L^{-1}(W+2^a H^2).
\]
This map sends \(\mathcal L\) into itself, and is contracting by at least one digit because \(H^2-K^2\) is in \(\mathcal L\) and inherits the divisibility of \(H-K\). The contraction gives existence and uniqueness. Conversely the remainder after dividing the output increment by \(2^a\) is \(-2^a H^2\in L(\mathcal L)\), so every nearby input gives an element of the asserted coset. This is a local inversion statement at a **specified** integral lift; exact resonances in the full derivative are not covered. It does not replace the marked centralizer tests for global branch existence.

There is a complementary use in [Ramanujan's same-seed Cayley fiber](ramanujan_wild_schur_marked_fiber_cayley_smith_count_20261212.md). The even skew-adjoint anti-intertwiner \(Z\) gives a **symmetric** form \(AZ\) on the quotient. An off-diagonal summand between two marked blocks is still an arbitrary \(r\times s\) matrix, with the reverse summand determined by transpose. Its anti-intertwiner equation is the same linear Kronecker operator. Thus at depth \(N\) the cross block contributes \(q^{\sum_k\min(N-1,\sigma_k)}\) to that fiber count, with infinite valuations for zero factors. This is a *kernel* count for a fixed known target, different from the *image* fraction for nearby targets above. No assertion about the independent diagonal summands is needed for the cross-block factor.

**Two loss tests.** At \(t=1\), two 2-blocks have cross exponents \((2,2)\) and two unit factors. Splitting each into two 1-blocks gives four exponents 1. The characteristic polynomial and eventual index are unchanged, but the first-digit image fractions are \(q^{-2}\) and \(q^{-4}\). More sharply, replacing an off-diagonal Jordan shift of a 2-block by \(2^uN_2\) gives cross exponents \((\min(t,u),2t-\min(t,u))\) against a 1-block. The choices \(u\) and \(u+1<t\) have identical rational Jordan form and agree modulo \(2^u\), but have different heights. Such blocks can be embedded in the symplectic quotient using the hyperbolic doubling \(\operatorname{diag}(C,C^{\mathsf T})\) on dual Lagrangians and a separate zero balance plane, as in the marked seed construction. For example use \(\alpha=0,\beta=1-\Delta\) with \(t\ge1\) and \(\Delta\ne0\); none of the eigenvalue sums in this doubled example is exactly one, so the full deep-coset conclusion applies as well. No binary rank formula can recover the missing integral height.

## Exact replay and archive lenses

For each \(1\le r\le s\le7,\ 1\le t\le8\), use \(\Delta=3\cdot2^t\). Form the big lower-triangular Kronecker matrix and the smaller binomial matrix and do Smith elimination modulo \(2^{rs t+10}\), always pivoting on the least valuation and dividing the remaining row coefficients by that pivot's power of 2. Compare nonunit factors, the largest-factor inverse formula, and the corner expression where its threshold holds. All 224 reduced/full and height comparisons passed; the corner formula passed in the 212 cases on its stated range. The \(r=2,s=4,t=1\) case is a hostile control below that range.

- [March exact integer DP and gcd reduction](https://github.com/eliottcassidy2000/math/commit/d2a2deeb37457ec6277de33f0bd48df27598a8b0) keeps an integral denominator reduction rather than replacing it by a floating approximation. Here the small cokernel presentation retains every divisor valuation, not just rational rank.
- [June skew-Sylvester doubling, THM-447 through THM-452](https://github.com/eliottcassidy2000/math/commit/1bb7638704d0d03a0f91ac69784626f58c460f73) shows why a marked block and its mate should be specified before extrapolating a one-block rule. The cross term here is a tensor of two separate chains, not an internal alternating square.
- [October nilpotent Syracuse transfer, THM-4821](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a) distinguishes a collapsed spectrum from binomial information in its nilpotent block. Here the same binomial expansion reads the exact denominator of the inverse, with binary carries deciding which displacement is worst.
