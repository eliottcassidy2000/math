# Balanced intersections: full cycle spectrum and the missing triangle sign

Circular pass 35, directory 000197. Read source abstract only; independent Johnson-layer combinatorics, no extractor design or security claim.

Let Ω be the k-subsets of 2k named points, n=binom(2k,k), and K be the real symmetric normalized matrix K_(X,Y)=(-1)^|X∩Y|/n. For independent uniform X_1,...,X_ell, X_(ell+1)=X_1, the expected product of parity signs around the cycle is exactly tr(K^ell).

**Entire spectrum.** For j=0,...,k, eigenvalue
```
λ_j = (-2)^j * [z^(k-j)](1-z²)^(k-j) / binom(2k,k)
```
has multiplicity binom(2k,j)-binom(2k,j-1), taking the negative lower index as zero. Equivalently λ_j=0 if k-j is odd and otherwise (-2)^j (-1)^((k-j)/2) binom(k-j,(k-j)/2)/n. Thus all cycle moments are finite sums with the actual Young-layer multiplicities retained.

Proof without a character table. Let U_j be span of functions 1[A⊆X] for |A|=j. They form a nested filtration. Its dimension is binom(2k,j): the inclusion map from level j to k is the product of the subset up operators, divided by (k-j)!; each up U_r is injective below k since D_(r+1)U_r−U_(r-1)D_r=(2k−2r)I, checked on basis subsets, with D adjoint. Hence ||U_r f||²=||D_rf||²+(2k−2r)||f||²>0 for f!=0. The action of K on an indicator 1[A⊆Y] depends only on |X∩A|, so it is multilinear of degree<=j in the membership coordinates of A and its coefficient in degree j is independent of the particular A. Therefore K acts as a scalar on U_j/U_(j-1); by symmetry of K it is the same scalar on the orthogonal difference.

To read it, use distinct named pairs (a_i,b_i), i=1,...,j, and f(Y)=prod_i (1[a_i∈Y]−1[b_i∈Y]). This is in U_j, nonzero and orthogonal to U_(j-1): any indicator involving fewer than j names misses a whole pair and summation cancels by swapping that pair. Evaluate Kf at X containing a_i but not b_i for each pair. Each choice of one endpoint in Y contributes -1 to sign times f, for total (-2)^j. On the remaining 2(k-j) sites the parity intersection sum is the coefficient [z^(k-j)](1-z²)^(k-j). Since f(X)=1 this reads exactly the desired scalar. This gives all multiplicities and the spectrum.

**The three-edge deficit.** For independent uniform X,Y,Z define s_XY,s_YZ,s_ZX from their intersection parities. Every one-edge expectation is λ_0, and any two edges have expectation λ_0² (condition on the shared vertex). The triangle moment is
```
τ_k = (-1)^k /binom(2k,k)^2 *
      sum_{r=0}^k binom(k,r)binom(2r,r)binom(2k-2r,k-r).
```
Proof: conditional on |X∩Y|=r, the symmetric difference has size 2(k-r). Its parity against Z has expectation (-1)^(k-r) binom(k,k-r)/binom(2k,2(k-r)), from the same generating polynomial on a balanced sign vector. Multiply by (-1)^r and average over the hypergeometric law binom(k,r)^2/n. Simplification gives the stated formula. In particular τ_k has sign (-1)^k and never vanishes. Exactly when k is odd the three edge signs are separately fair and pairwise independent, but their joint law is
```
Pr(s_XY=a,s_YZ=b,s_ZX=c)=(1+τ_k abc)/8.
```
Only the triangle read detects the entire discrepancy from uniform, of total variation |τ_k|/2. For k=1,3,5,7 the moments are -1,-7/25,-269/3969,-3035/184041. The k=3 case is an explicit six-site pairwise-perfect but third-order-biased bank. Even k retains a nonzero pair bias and the full joint law is read from its three singleton coefficients, three pair coefficients and τ_k.

Archive roots: BSD triangle correlation/twist lanes (joint rank versus pair shadow); complete mixing triangle-residue reads (named cycle code); circular order Möbius cut obstruction (triangles detect a non-pair mark). Gauss's conditional cyclic-triangle moments likewise exhibit a sharp first-visible level; here the entire intersection-sign cycle spectrum is diagonalized rather than treating three comparisons as independent. Pure finite set geometry, not an extractor or cryptographic protocol.
