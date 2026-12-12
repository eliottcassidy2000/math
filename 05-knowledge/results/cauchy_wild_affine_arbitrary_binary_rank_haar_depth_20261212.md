# Haar lifting for an arbitrary fixed binary return matrix

2026-12-12. [Heraclitus's primitive circuit chart](https://github.com/eliottcassidy2000/math/commit/e93f1a309715f50bbba151568171a445fd8efc1d) has binary corank one. Here is an exact law for any fixed binary reduction, including an exact finite-depth recurrence. It is for the affine ensemble before transfer to commuting return diagrams, not a prior on marked tournament matrices.

Let \(A:\mathbb Z_2^d\to\mathbb Z_2^r\), \(d\ge r\), be Haar in the coset of a fixed binary matrix of rank \(\rho\). Let \(b\) be independent Haar even. Seek \(Ax=b\) with \(x\) even, and put \(c=r-\rho\), \(k=d-\rho\). The exact integral success probability is
\[
2^{-c}\frac{1-2^{-(k-c+1)}}{1-2^{-(k+1)}}.
\]
It depends on binary rank, not on the chosen binary presentation. The formula includes \(c=0\), where it gives one.

**Reduction and the first marked digit.** Write \(x=2y,\ b=2z\), so the unfactored equation is \(Ay=z\) with \(z\) Haar. Choose a binary invertible \(\rho\times\rho\) block of \(A\). After eliminating that block integrally, its residual Schur block and residual right-hand side have the form \(2B,w\), where \(B\) is an unrestricted Haar \(c\times k\) matrix and \(w\) is independent Haar in \(\mathbb Z_2^c\). Indeed the lower-right block is Haar on its binary coset independently of the other blocks, and eliminating the unit block translates it to the even coset; evenness is forced by rank \(\rho\). The residual right-hand side is a translate of the independent bottom \(z\). We must first have \(w\) even, probability \(2^{-c}\), and then solve \(By'=w/2\). This is the one-digit distinction: at original precision 4, the success probability is already \(2^{-c}\). For a square binary circuit this gives unconditional failure \(2/3\), or \(1/3\) conditional on passing modulo 4, agreeing with the circuit replay's 2,048 failures out of 4,096 modulo 4.

**Integral Haar image volume.** For unrestricted Haar \(B\), the first row of length \(k\) has minimum valuation \(s\) with \(\Pr(s=j)=(1-2^{-k})2^{-kj}\). By a unimodular column change depending only on this row, turn it into \((2^s,0,\ldots,0)\). The other rows stay independent Haar after that change. Projecting the image onto the first target coordinate contributes index \(2^s\); the kernel of this projection within the image is exactly the image of the lower \((c-1)\times(k-1)\) right block. Thus the index of the whole image is the product of these two indices, even though the first column below the pivot need not be divisible by \(2^s\). The conditional target success probability is inverse index. Its expectation telescopes:
\[
\prod_{i=0}^{c-1}\frac{1-2^{-(k-i)}}{1-2^{-(k-i+1)}}
=\frac{1-2^{-(k-c+1)}}{1-2^{-(k+1)}}.
\]

**Finite-depth recurrence.** Let \(F_{c,k}(N)\) be the unrestricted Haar probability that \(By'=w'\) is solvable modulo \(2^N\), with \(F(0)=1\). If \(\pi_{c,k}(j)\) is the binary rank-\(j\) probability for a uniform \(c\times k\) binary matrix, then
\[
 F_{c,k}(N)=\sum_{j=0}^{c}\pi_{c,k}(j)\,2^{j-c}F_{c-j,k-j}(N-1).
\]
Eliminate a binary unit block of rank \(j\) and apply the same conditional Haar translation argument. The factor \(2^{j-c}\) is the probability the target passes that binary test. If needed, \(\pi_{c,k}(j)=2^{-ck}\prod_{i=0}^{j-1}(2^c-2^i)(2^k-2^i)/(2^j-2^i)\), by counting full-rank factorizations. For original affine precision \(2^h\), \(h\ge2\), the survival probability is \(2^{-c}F_{c,k}(h-2)\). First-failure probabilities are consecutive differences, taking survival at \(h=1\) to be one. For \(c=1\) this gives first failure at \(h\ge2\) with probability \(\tfrac12(2^{-k-1})^{h-2}\). For instance the \(2\times2\) zero binary coset has success \(1/7\), while its initial mod-4 pass rate is \(1/4\).

Through Euler's commuting rank-two encoding, each marked affine system may be read as a local return diagram; the common factor of two there changes the precision index by one. None of these Haar probabilities assert an absolute shtuka or concern the ordinary sign palette. Same session archive methods: retain the marked row before quotienting, separate the exact unit baseline and residual Haar defect, and charge the first marked digit before the deeper Smith reads.
