# Complementary divisors cancel every three-bit mask

**PROVED.** Use the [one-round rank matrix](fermat-first-round-rank.md) and [missing-mask convention](fermat-first-round-masks.md), with \(n\ge3,\ k=2^n,\ q=2^k,\ P=q+1\). A unitary divisor \(d\parallel P\) is a divisor with \(\gcd(d,P/d)=1\). Write \(L_d(r)=[d\mid r]\) on residues. For any pair of complementary nontrivial unitary divisors \(d,e\), put
\[
      v_{d,e}=L_d+L_e,\qquad h=v_2(d-1)=v_2(e-1).
\]
This word lies in the first-round kernel, vanishes at zero and is invariant under doubling and tripling. On the \(k\) bits of \(x=r-1\), it satisfies
\[
   \boxed{\min\{s:c_s(v_{d,e})=1\}=2^{h+1}-1,\qquad
          3k/4\le k-h-1\le\deg v_{d,e}\le k-4.}
\]
Such a pair exists at every composite Fermat number because a Fermat number is never a proper prime power. No squarefreeness hypothesis is needed. The upper bound is attained at \(F_5\).

There is also a single word \(t_*\) marking nonzero residues divisible by at least one **full prime power** \(p^a\parallel P\) with \(a\ge1\). It coincides with the nonzero nonunit word \(t\) when \(P\) is squarefree. At any composite
\[
  t_* = \sum_{1<d<P,\ d\parallel P} L_d,
  \qquad \min\{s:c_s(t_*)=1\}=
          \sum_{p^a\parallel P} 2^{v_2(p^a-1)}-1,\qquad
  \deg t_*\le k-4,
\]
where the last sum runs over full prime powers. The lower bound \(\deg t_*\ge3k/4\) holds for \(n\ge3\). Indeed if a nonzero residue contains \(j\) full prime powers the sum of indicators reads \(2^j-1\) modulo two, and at zero it reads an even number. Group complementary divisors to see that \(t_*\) inherits both kernel membership and the upper bound. This replacement accounts for repeated factors. The upper bound for \(t\) itself in their presence is left **OPEN**.

## Kernel and first mask

For any partition of the full prime powers into at least two blocks, take the products \(b_i\) in the blocks. Let \(v\) sum \(L_d\) over all nonempty proper subproducts \(d\). Two blocks give \(v_{d,e}\), and singleton blocks give \(t_*\). The Fourier transform of \(L_d\) indicates frequencies of additive order dividing \(d\), by summing a geometric progression of odd length. A proper subproduct omits an entire prime, so its transform avoids additive order \(Q=\operatorname{rad}(P)\). The one-round row has Fourier support contained in this layer. Thus \(v\) is in the kernel.

At each nonzero frequency the transform of \(v+1_{\ne0}\) sums, over all subproducts including the empty and full ones, the indicators that the order divides the subproduct. At zero both sides vanish. Consequently the moment series for the missing masks is
\[
       \frac{X}{1+X}\left(\prod_i D_{b_i}\right)(1/X),
       \qquad D_b F(X)=F(X)+F((1+X)^b+1).
\]
Indeed sum the logarithmic derivatives of \((1+X)^d+1\) over all subproducts, as in the [formal parameter calculation](fermat-first-round-masks.md#fourier-support-and-a-formal-parameter). The root one occurs an even number of times. The substitution proof there uses only \(b_i\equiv1\pmod4\), so the first mask is \(\sum_i 2^{v_2(b_i-1)}-1<q-1\). Removing \(1_{\ne0}\) leaves it unchanged.

For two blocks, \(de=1+2^k\) implies equal depths \(h\), and the [proper divisor bound](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md) gives \(h<k/4\). For at least three blocks the [same block bound](fermat-first-round-masks.md#from-the-first-mask-to-a-degree-bound) applies to their depths. This proves the lower bounds.

## Reduce three missing bits to one signed intersection

Every \(L_d\) for a proper nontrivial unitary divisor has \((P/d-1)/(2k)\) doubling orbits away from zero, an even number by the Euler–Lucas congruence. Thus all coefficients missing fewer than three bits vanish by the [signed rotation count](fermat-carry-fourier-degree.md#exact-degree-of-the-mark-itself). To treat three bits it suffices to prove that each complementary pair contributes zero.

Let \(y\) run through the nontrivial \(d\)-th roots in characteristic two. Put
\[
       \lambda(y)=1/(1+y),\qquad U(y)=\lambda(y)^2+\lambda(y).
\]
By the [Fourier mask formula](fermat-carry-fourier-degree.md#all-masks-including-the-empty-one), the three-bit coefficient of \(v_{d,e}\) is the sum of \(\lambda(y)^s\) on these roots and on the corresponding \(e\)-th roots, for \(s\) of binary weight three. Squaring permutes each set of roots, so divide \(s\) by its lowest power of two and write it as \(1+2^i+2^j\). Pair \(y,y^{-1}\), which replaces \(\lambda\) by \(1+\lambda\) and fixes \(U\). With \(S_i=\lambda+\lambda^{2^i}=\sum_{a<i}U^{2^a}\), the paired term is
\[
                1+U+S_i+S_j+S_i S_j .
\]

For \(N=(d-1)/2\) there is an even number \(N\) of pairs. Moreover
\[
           U(y)=\sum_{1\le l\le N,\ l\ \mathrm{odd}}
                     (y^{2l}+y^{-2l}).
\]
Indeed \(\lambda(y)=\sum_{1\le j<d,\ j\text{ odd}}y^j\), and adding its square leaves precisely the exponents congruent to \(2,3\bmod4\). Each symmetric pair of nonzero exponents sums to one over the inverse pairs of roots. Hence \(\sum U=N/2=0\) in characteristic two. All terms except \(S_i S_j\) disappear.

The remaining moments reduce by Frobenius to
\[
     M_b(d)=\sum_{\{y,y^{-1}\}} U(y)U(y)^{2^b}.
\]
The diagonal \(b=0\) gives zero. As \(2^k\equiv-1\pmod d\), we have \(M_{k-b}(d)=M_b(d)\), so take \(1\le b\le k/2\). Write \(A=2^b\). Multiplying the two symmetric sums and summing over inverse pairs gives
\[
      M_b(d)=\#\{l\le N:\ l\text{ odd},\ |A l|_d\text{ odd}\}\pmod2 ,
\]
where \(|r|_d\in[0,N]\) denotes least absolute residue. Indeed for each pair of odd indices the sum and difference exponents contribute one each unless zero modulo \(d\), in which case that contribution vanishes.

## The reciprocal involution

Since \(A\) is even and \(d\) odd, \(|A l|_d\) has the parity of \(\lfloor A l/d+1/2\rfloor\). Count this floor by odd thresholds \(j<A\) with \(l>dj/(2A)\). There are an even number of odd \(l\le N\), so counting the complementary interval gives
\[
       M_b(d)=\sum_{1\le j<A,\ j\ \mathrm{odd}}
                  \left\lfloor\frac{dj}{4A}+\frac12\right\rfloor
                    \pmod2 .                                     \tag{1}
\]
For \(A=2\) this is zero because \(d\equiv1\pmod{16}\). For \(A\ge4\), we have \(de\equiv1\pmod{8A}\) since \(b\le k/2\).

Match each odd \(0<j<A\) with the unique odd \(0<j'<A\) such that
\[
     dj=2A m+\epsilon j',\qquad
     ej'=2A m'+\epsilon j,\qquad \epsilon\in\{1,-1\}.
\]
This is a permutation by signed reduction modulo \(2A\). As \(e\equiv1\pmod4\), we get \(m'\equiv-\epsilon m\pmod4\). The summand in (1) is \(m/2\) for even \(m\), and \((m+\epsilon)/2\) for odd \(m\). Thus the paired parities differ exactly when \(m\) is odd and \(\epsilon=1\), equivalently
\[
                           dj\bmod 4A\in(2A,3A).
\]
These discrepancies come in pairs under \(j\mapsto A-j\). Indeed \(d\equiv1\pmod4\) makes the interval stable under \(r\mapsto A-r\bmod 4A\), and \(A/2\) is even. This proves \(M_b(d)=M_b(e)\) for every required lag. All three-bit masks cancel, proving the upper bound.

This gives a uniform necessary shape for an explicit null vector whenever \(P\) is composite. Proving it is nonzero without that assumption remains **OPEN**.

## A four-bit coefficient from three bits of the odd part

**PROVED.** For \(d,e\) as above write \(A=2^h,\ d=1+A m,\ e=1+A n'\), so \(m,n'\) are odd and \(m+n'\equiv0\pmod A\). Then
\[
   \boxed{c_{1+2+A+A^2}(v_{d,e})=
              [m\equiv3\text{ or }5\pmod8].}
\]
In particular \(\deg v_{d,e}=k-4\) whenever the odd part of \(d-1\) is \(\pm3\bmod8\). This conclusion uses the three-bit cancellation for its upper bound.

To count the contribution from \(L_d\), write \(r=dj\), \(1\le j<e\). Prescribing bits zero and one of \(x=r-1\) to vanish forces \(j=1+4s\) with \(0\le s<B n'\), where \(B=A/4\). Since \(m\) is odd, bit \(h\) vanishes precisely for
\[
       s=2B l+B+u,\qquad 0\le l<(n'-1)/2,\quad 0\le u<B .
\]
Indeed \(x=4s+A m(1+4s)\), so bit \(h\) is the complement of bit \(h-2\) of \(s\). Now \(4s=A(2l+1)+4u\). Put \(c=(m+1)/2\). Substitution gives
\[
  \left\lfloor\frac{x}{A^2}\right\rfloor
      =m(2l+1)+\left\lfloor\frac{l+c+2mu}{2B}\right\rfloor .
\]
Here \(4u<A\) cannot introduce another carry. Bit \(2h\) vanishes exactly when the last floor is odd.

As \(l\) runs, the interval of \(l+c\) ends just before a multiple of \(2B\), since \((m+n')/2\equiv0\pmod{2B}\). A full aligned block contributes even parity for each \(u\), because \(2mu\) is even. Let \(c_0=c\bmod 2B\), and \(R_u=2mu\bmod 2B\). For the remaining block from \(c_0\) through \(2B-1\), the parity after summing over \(u\) is
\[
       \sum_{0\le u<B}\left((2B-c_0)\lfloor mu/B\rfloor
                                  +\min(R_u,2B-c_0)\right)\pmod2 .
\]
Translating the block adds a constant to each floor, disappearing over the even number \(B\) of choices of \(u\). If \(c_0\) is even, every term vanishes modulo two. Otherwise \(m\equiv1\pmod4\), and \(\sum_u\lfloor mu/B\rfloor=(m-1)(B-1)/2\) is even because the remainders permute \([0,B)\). The \(R_u\) permute the even residues modulo \(2B\), so exactly \((c_0-1)/2\) minima are odd. Thus \(L_d\) contributes \([m\equiv5\pmod8]\). The other summand contributes \([n'\equiv5\pmod8]\). Since \(n'\equiv-m\pmod8\), the result follows.

The condition is sufficient. At \(F_6\) this particular coefficient vanishes, yet mask \(131331=1+2+2^8+2^{17}\) gives degree \(60\).

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_complementary_masks.py`. The [checker](../04-computation/experiments/fermat_complementary_masks.py) compares signed intersections, floor sums and reciprocal pairs on \(d\equiv1\pmod{16},\ 1\le d\le2048,\ 1\le b\le10\). At \(F_5\) through \(F_8\) the two complementary prime factors agree at all reduced lags, with respectively \(3,13,24,56\) common nonzero moments. At \(F_5\) those lags are \(13,14,15\). The four-bit mask \(16515=1+2+2^7+2^{14}\) has odd count, proving \(\deg t_*=28\).

The quartic formula is checked for \(5\le h\le7\), every odd
\(1\le m<2^{h+1}\), and the inverse of \(1+2^h m\) modulo \(2^{2h+1}\).
For \(F_5,\ldots,F_8\) the masks \(16515,131331,262659,4196355\)
respectively give exact degrees \(28,60,124,252\).
