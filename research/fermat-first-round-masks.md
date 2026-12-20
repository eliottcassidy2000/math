# The exact first differing mask of a Fermat row and a null vector

**PROVED.** Use the [one-round Nim row](fermat-first-round-rank.md) for \(n\ge3,\ k=2^n,\ q=2^k,\ P=q+1\). On all residues modulo \(P\) put
\[
  U=(\mathbb Z/P)^\times,\quad a=1_{U^2\cup 3U^2},\quad
  u=1_U,\qquad z=a+u,\qquad t=1_{\ne0}+u \quad\text{over }\mathbb F_2 .
\]
Both \(z,t\) lie in the additive kernel of \(a\) for every index. The former marks unused units, the latter marks proper nonunits (nonzero nonunits). These disjoint words vanish at zero and are nonzero exactly at a composite. Neither definition requires a factorization. If \(\{a_c(x)=a(cx)\}\) uses one multiplier per coset of \(U^2\cup3U^2\) in \(U\), then \(u=\sum_c a_c\). These are multiplicative dilations.

For spatial degrees take \(x=r-1\in[0,q)\) in bits, so \(r\) traverses all nonzero residues. For a word \(f\) write
\[
             c_s(f)=\bigoplus_{\substack{0\le x<q\\ x\mathbin{\&}s=0}}
                          f(x+1),\qquad 0\le s<q .
\]
This is the coefficient of the multilinear monomial missing the positions of \(s\). Write \(Q=\operatorname{rad}(P)\), \(\nu=\omega(P)\) and
\[
             h_p=v_2(p-1),\qquad H=\sum_{p\mid Q}2^{h_p}.
\]
Then
\[
 \boxed{\ \min\{s:c_s(a)\ne c_s(z)\}=H-1.\ }                    \tag{1}
\]
The sum counts each prime once even for repeated factors. At a prime \(H=q\). At a composite \(H<q\) and \(H\le\nu\,2^{k/4-1}\) by the [depth bound](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md). On the nonzero residues the constant one affects only \(c_{q-1}\), hence
\[
   \boxed{\ \min\{s:c_s(t)=1\}=H-1\quad\text{at every composite}.\ }
\]
At every composite with \(n\ge33\),
\[
               \max(\deg a,\deg z)\ge\deg u=\deg t\ge 3k/4.            \tag{2}
\]
At least one individual first-round multiplicative dilation also has degree at least \(3k/4\). Equation (1) forces one of the two words to have the coefficient in question. It need not specify which.

## Fourier support and a formal parameter

Use the [first-round Fourier calculation](fermat-first-round-rank.md#the-fourier-image-is-a-single-translate). At any common choice of primitive root in characteristic two, \(\widehat u\) is the indicator of frequencies of additive order \(Q\). The support of \(\widehat a\) is contained there, so \(\widehat a\widehat z=0\). As the words are even under negation this is precisely the claimed kernel relation for the matrix \(a(i+j)\). The Fourier transform of \(1_{\ne0}\) is one on all nonzero frequencies and zero at the origin. Thus \(\widehat t\) vanishes on every frequency of additive order \(Q\), giving the other kernel relation. The vector \(z\) is nonzero exactly when \(|U/(U^2\cup3U^2)|=2^{\nu-1}>1\), which for Fermat numbers is equivalent to compositeness as in the rank calculation.

For primitive \(Q\)-th roots \(y\) put \(\lambda_y=(1+y)^{-1}\). By the [Fourier coefficient formula](fermat-carry-fourier-degree.md#all-masks-including-the-empty-one), \(c_s(u)=\sum_y\lambda_y^s\), since \(\widehat u(0)=0\). Extend the right side to all \(s\ge0\) and form its generating series \(M(X)\). There are an even number of roots, hence with cyclotomic polynomial \(\Phi_Q\) reduced modulo two,
\[
 M(X)= X\,\frac{\Phi_Q'(1+X)}{\Phi_Q(1+X)}
     =\frac{X}{1+X}\sum_{d\mid Q}\frac1{(1+X)^d+1}.              \tag{3}
\]
Indeed each logarithmic derivative term gives \(X/(1+y+X)\), and adding one converts it to \(1/(1+\lambda_y X)\). The second equality uses Möbius inversion in the cyclotomic factorization. All the Möbius signs reduce to one, every \(d\) is odd, and the \(2^\nu\) constant terms cancel.

## Why collisions of equal depths are ordinary carries

Act on binary Laurent series by
\[
         \sigma_d(X)=(1+X)^d+1,\qquad D_p=1+\sigma_p,
\]
with \(\sigma_d\) meaning substitution. Since substitutions compose by multiplication, the sum in (3) is \(\prod_{p\mid Q}D_p(1/X)\), with the product denoting composition. The apparent cancellation between equal depths matters here.

Put \(B=X^2/(1+X)=(1+X)+(1+X)^{-1}\). The involution \(\sigma_{-1}\) fixes \(B\). Its invariant power series are exactly \(\mathbb F_2[[B]]\). Indeed a power series splits uniquely as \(F(B)+XG(B)\) by the even and odd leading orders. The involution changes \(X\) to \(X+B\), forcing \(G=0\) on invariants. Also \(\sigma_{-1}(1/X)=1+1/X\), so \(D_p(1/X)\) is invariant. For \(h=h_p\) and \(b=2^h\), put \(v=(1+X)^{p-1}+1=X^b+\cdots\). Thus
\[
 \sigma_p(X)=X+(1+X)v,\qquad
 D_p(1/X)=X^{b-2}+\cdots=B^{b/2-1}+\cdots .
\]
Next,
\[
          D_p B=Bv+(1+X)^{-1}v^2/(1+v)
                =B^{1+b/2}+\cdots .
\]
The two summands before conversion to \(B\) have orders \(b+2\) and \(2b\), with \(b>2\). Therefore on a \(B\)-series whose leading order \(t\) is positive and odd, \(D_p\) raises that order by **exactly** \(b/2\). The leading term is contributed once by the degree-\(t\) monomial since \(t\) is odd. Higher degrees cannot contribute so early. The new order stays odd.

The first operator starts with odd order \(2^{h_p-1}-1\). All the others add their individual \(2^{h_p-1}\), giving final \(B\)-order \(H/2-1\). The factor \(X/(1+X)\) in (3) leaves \(X\)-order exactly \(H-1\). Since \(H\le\sum_{p\mid Q}(p-1)\le P-1=q\), this is a genuine physical mask. This proves (1).

## From the first mask to a degree bound

A coefficient missing \(H-1\) has degree \(k-\operatorname{popcount}(H-1)\). With \(h_*=\min h_p\),
\[
             \operatorname{popcount}(H-1)\le h_*+\nu-1
\]
by taking one minimal term minus one, then adding the other powers of two. For two distinct primes with no multiplicities, \(h_*<k/4\) suffices. When there are at least three factors counting multiplicity, group them into three nontrivial factors. Each is one modulo \(2^{h_*}\). The [three-factor estimate](heraclitus-fermat-multiple-deep-factors-bounded-fringe.md#the-elementary-three-factor-strengthening) gives \(14h_*+8\le3k\) since \(h_*\ge n+2\). Also \(\nu< k/(n+2)\) by the same elementary factor congruence. At \(n\ge33\) the sum of \(3/14\) and \(1/(n+2)\) is less than \(1/4\). This proves (2).

For example, the two known components \(641,6700417\) of \(F_5\) both have \(h_p=7\). Their combined first differing mask is \(255\), not zero and not \(127\). This is an identity about the first disagreement in numeric mask order. The highest degree uses the smallest number of set bits of **any** disagreement.

**Exact window length.** At any composite put \(w=\lfloor\log_2(H-1)\rfloor\). Prescribe any \(w\) consecutive cyclic positions of \(x\), with any assignment. The number of proper nonunits in this face is even. **Every** window of length \(w+1\) has some assignment with odd count. Indeed the all-zero conditions for low masks \(s<2^w\) span all functions of the low \(w\) bits by expanding products of bits and complemented bits. The first odd condition at \(H-1\) is a disjoint union of assignments of the low \(w+1\) bits. Multiplication by two on \(r\) rotates \(x\) with a complemented seam and preserves \(t\), giving the result on all windows.

**Upper degree.** All of \(a,z,u,t\) have degree at most \(k-3\). Every doubling orbit has \(2k\) points on the nonzero residues. Each orbit contributes zero to coefficients missing fewer than two bits and contributes the parity of the separation for any two missing bits, by the [signed rotation count](fermat-carry-fourier-degree.md#exact-degree-of-the-mark-itself). The orbit count for \(a\) is \(\varphi(P)/(2^{\nu-1}\cdot 2k)\), even since every \(h_p\ge n+2\). The orbit counts for \(u\) and \(1_{\ne0}\) are even too. Linearity now gives the claim.

## A complementary rank reduction at half the width

**PROVED.** A nonconstant kernel word can also be sought at substantially lower degree, without imposing the unused-unit support of \(z\). For every composite \(P\), the additive matrix of \(a\) has a nonzero binary kernel word vanishing at the origin, invariant under doubling, and of degree at most \(k/2-1\) on the bits of \(r-1\). At a prime its only kernel word vanishing at the origin is zero.

Indeed sign identification is the affine quotient onto the \(k-1\) dimensional odd-word space \(E\) of [the carry rule](fermat-rule90-tripling.md#2-the-exact-update-with-carries). The polynomials there of degree at most \(k/2-1\) have dimension \(2^{k-2}=q/4\), exactly half by binomial symmetry. Rotation acts on this space with \(k\)-th power one. Thus rotation plus the identity is nilpotent of index at most \(k\), and its kernel has dimension at least \(q/(4k)=N/2\), writing \(N=q/(2k)\). Lift these invariant words to nonzero residues and set the value at zero equal to zero.

In frequency coordinates the image under the matrix is supported on \(\operatorname{supp}\widehat a\) and constant on each doubling orbit, with binary values by Frobenius. All such orbits have size \(2k\) because \(2^k=-1\) modulo every nontrivial divisor. The [rank bound](fermat-first-round-rank.md) at composites is strictly below \(q/2\), giving image dimension strictly below \(N/2\). At primes the kernel is spanned by the constant word on all residues by the same rank theorem.

The low-degree word is obtained by dimension and need not be invariant under tripling. Establishing nonzero kernel without assuming a composite remains **OPEN**.


## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_first_round_masks.py`. The [checker](../04-computation/experiments/fermat_first_round_masks.py) uses an inclusion-exclusion histogram of low bits with a subset transform. The first masks of \(u\) at \(F_3\) through \(F_8\) are \(255,65535,255,511,1023,4095\), respectively. It independently checks both kernel words by cyclic convolution of the direct chip read at \(F_3\) and the three auxiliary composite moduli \(17\cdot73,17\cdot73^2,17\cdot41\cdot89\). Only the first convolution test is a Fermat number.
