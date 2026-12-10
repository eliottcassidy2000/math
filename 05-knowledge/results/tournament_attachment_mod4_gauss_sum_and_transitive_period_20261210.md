# The attachment cut has a mod-four Gauss sum, with a 6–12–24 clock on a transitive backbone

December 10, 2026. This complements the [exact attachment cut](https://github.com/eliottcassidy2000/math/commit/61bf3da9fa9a2027c2aac842e1768f36a9000ae4) and [its real mean–variance law](https://app.slack.com/archives/C0CR5PHT4LR/p1796897487679489). The rank below is for the **full odd-cycle attachment response**, not the already-studied parity of cyclic triangles alone.

## The whole residue distribution needs only a binary quadratic form

For uniform attachment bits \(x_i=\mathbf1_{i\in U}\), let \(f(U)=(H(T_U)-H(T))/2\). Write \(a_i=\sum_j C_{ij}\) and \(w_{ij}=C_{ij}+C_{ji}\) for the exact cut data. Then
\[
 f(U)\equiv Q(x):=\sum_i a_i x_i+\sum_{i<j}w_{ij}x_ix_j\pmod2.
\]
Its alternating polar matrix \(B\) has \(B_{ij}=w_{ij}\bmod2\) off the diagonal, and zero diagonal. Its bilinear rank r is even. If \(Q\) is nonzero on \(\ker B\), then the two values of Q are equally frequent, since translation by an offending radical vector exchanges them. Otherwise \(Q\) descends to the nonsingular quotient and
\[
 {\mathbb P}(H(T_U)\equiv H(T)\!\!\pmod4)
      =\tfrac12\big(1+\epsilon\,2^{-r/2}\big),\qquad
 \epsilon=(-1)^{\sum_{\ell=1}^{r/2}Q(e_\ell)Q(f_\ell)}.
\]
Here \((e_\ell,f_\ell)\) is any symplectic basis of that quotient. To verify the sign, sum \((-1)^{Q}\) over each two-dimensional pair: the pair sum is \(2(-1)^{Q(e_\ell)Q(f_\ell)}\). Orthogonal pairs multiply, and the radical contributes its full size. Thus once the singleton and pair probes of the [cut reconstruction](chan_pak_minimum_strong_attachment_mincut_20261210.md) are available, Gaussian elimination gives the exact full residue distribution without scanning any attachment words.

There is also a third-moment readout of the real law. Write \(d_i=\sum_j(C_{ij}-C_{ji})\). In independent Rademacher bits \(\sigma_i\) the centered variable is \((\sum_i d_i\sigma_i-\sum_{i<j}w_{ij}\sigma_i\sigma_j)/2\). Hence
\[
 {\mathbb E}\big[(H(T_U)-{\mathbb E}H(T_U))^3\big]
   =-\frac34\left(\sum_{i<j}d_i d_jw_{ij}
                    +\sum_{i<j<k}w_{ij}w_{jk}w_{ik}\right).
\]
The only products with all variables appearing evenly are a pair of different linear terms plus their connecting quadratic term, and the three quadratic edges of a triangle; each has six permutations. Thus the second moment misses a triangle contraction and a signed divergence contraction, while the mod-four projection reads the binary rank instead.

## Transitive parent: square-of-a-path polar matrix

Take a transitive parent ordered \(1\to2\to\cdots\to n\). For \(j<i\), each even-order path from j to i corresponds to an even-size subset of the \(i-j-1\) intervening vertices. All complementary path counts are 1. Thus \(C_{ij}\) is odd exactly for \(i-j=1,2\). The opposite direction has no such paths. Its row sum a is odd only at vertex 2. Hence for \(n\ge2\),
\[
 Q_n(x)=x_2+\sum_{i=1}^{n-1}x_i x_{i+1}+\sum_{i=1}^{n-2}x_i x_{i+2}.
\]
The polar kernel is the recurrence \(v_{i-2}+v_{i-1}+v_{i+1}+v_{i+2}=0\) with \(v_{-1}=v_0=v_{n+1}=v_{n+2}=0\). Starting from \(v_1,v_2=A,B\), the unrestricted solution is the repeating six-block \((A,B,B,A+B,0,0)\). The two terminal conditions give the nullities
\[
\begin{array}{c|rrrrrr}
 n\bmod6&0&1&2&3&4&5\\ \hline
 \dim\ker B&0&1&0&1&2&1 .
\end{array}
\]

## The signed bias flips after 12 and returns after 24

Define \(S_n=\sum_{x\in\mathbf F_2^n}(-1)^{Q_n(x)}\). Keep four partial sums by the last two bits, in order 00,01,10,11. The length-two vector is \((1,-1,1,1)^T\). Appending a bit c after a,b uses the factor \((-1)^{c(a+b)}\), giving transition
\[
 T=\begin{pmatrix}
 1&0&1&0\\
 1&0&-1&0\\
 0&1&0&1\\
 0&-1&0&1
 \end{pmatrix},\qquad
 T^6=8\begin{pmatrix}0&0&0&1\\0&0&1&0\\0&-1&0&0\\-1&0&0&0\end{pmatrix}.
\]
Thus \(S_{n+12}=-64 S_n\). The initial values from n=2 through n=13 are
\[
             2,\,4,\,8,\,8,\,8,\,16,\,16,\,0,\,0,\,0,\,-64,\,-128 .
\]
At n=1, \(S_1=2\), consistent with the same recurrence. Consequently \(2^{-n/2}S_n\) is exactly 12-antiperiodic and 24-periodic, with zero bias exactly at \(n\equiv9,10,11\pmod{12}\). The probability of a \(1\bmod4\) child is \((1+2^{-n}S_n)/2\). The three clocks have distinct jobs: six controls polar nullity, twelve reverses sign, and twenty-four restores the normalized bias.

This describes residue frequencies of random one-vertex attachments, not existence of a specified integer child such as \(2H+1\).
