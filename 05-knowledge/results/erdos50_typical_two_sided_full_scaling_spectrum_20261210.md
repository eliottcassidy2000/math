# Typical totient points have infinite full slope and every bilateral mass exponent

The [dyadic rank comparison](https://github.com/eliottcassidy2000/math/commit/3ffcc18f599443d61271fb1f7e6e1eb7f5c68519) synchronizes the two one-sided exponents. Two distinct conclusions can now be read at almost every point of the totient law: both one-sided derivatives tend to \(+\infty\) along **all** radii, but the simultaneous power-law exponents of their masses have **every** value in \([0,1]\) as a subsequential limit. These are compatible because exponent 1 permits factors growing slower than a power.

Let \(F\) be the distribution function of \(\varphi(n)/n\), let \(\mu\) be its law, and put \(L_\pm(x,h)=\mu((x,x+h])\) and \(\mu([x-h,x))\), respectively. For \(\mu\)-a.e. \(x\in(0,1)\):
\[
   \lim_{h\downarrow0}\frac{L_+(x,h)}h
    =\lim_{h\downarrow0}\frac{L_-(x,h)}h=+\infty,
\]
and the cluster set, already along the dyadic radii, is
\[
 \operatorname{Clust}_{j\to\infty}
   \left(\frac{-\log L_+(x,2^{-j})}{j\log2},
         \frac{-\log L_-(x,2^{-j})}{j\log2}\right)
       =\{(s,s):0\le s\le1\}.
\]
The same conclusions hold in the log coordinate, where the orientation is reversed, and the same cluster set holds when all radii are allowed.

## The full derivative by inverting the distribution

The law is atomless and has full support. For the latter claim in the log model, the prime jumps tend to zero and their unweighted sum diverges; finite sums with all jumps smaller than a prescribed tolerance therefore approximate any positive point. Forcing the corresponding finite prefix has positive probability, and truncating still farther makes the independent tail less than the tolerance with positive probability. Hence \(F\) is a strictly increasing continuous bijection on \([0,1]\). It is singular, as in the classical totient distribution theorem (also following from [Sehrawat, Theorem 3.23](https://arxiv.org/pdf/2603.11196v18#page=51)).

Let \(Q=F^{-1}\) be the quantile homeomorphism. The Stieltjes measure \(dQ\) equals the pushforward \(F_*(dx)\) of Lebesgue measure, whereas \(F_*\mu\) is Lebesgue measure. If \(S\) is a Borel Lebesgue-null full-\(\mu\) set, \(F(S)\) has full Lebesgue measure and \(dQ(F(S))=0\) by injectivity. Hence \(dQ\) is singular, and the derivative of the monotone function \(Q\) is zero Lebesgue-a.e. At such a point \(u=F(x)\), the difference quotients of \(F\) at \(x\) are reciprocals of the corresponding difference quotients of \(Q\) at \(u\): put \(v=F(x+h)-F(x)\) and divide \(v\) by \(Q(u+v)-Q(u)\). The quotients of \(Q\) are positive before taking the limit, so both reciprocal limits are \(+\infty\). This standard inverse-law reasoning needs no prime-gap estimate and gives full limits rather than just unbounded subsequences.

## The synchronized scaling spectrum

The same [Theorem 3.23, equation (3.21)](https://arxiv.org/pdf/2603.11196v18#page=51) gives centered lower and upper local dimensions 0 and 1 for the ordinary totient law, both in the original and log coordinates. Let \(M_j=\mu([x-2^{-j},x+2^{-j}])\), \(D_j=-\log M_j/(j\log2)\). This centered statement is equivalent to \(\liminf D_j=0,\limsup D_j=1\), by monotonicity between consecutive dyadic radii. Moreover the numerator is nondecreasing, so
\[
                        D_{j+1}\ge\frac{j}{j+1} D_j .
\]
Thus downward crossings of any \(s\in(0,1)\) cannot overshoot by more than \(O(1/j)\) on the eventual bounded range. Since crossings occur arbitrarily late, every \(s\in[0,1]\) is a subsequential limit and no others are.

For the bilateral conclusion use the [rank comparison](https://github.com/eliottcassidy2000/math/commit/3ffcc18f599443d61271fb1f7e6e1eb7f5c68519): almost surely each \(L_\pm(x,2^{-j})\) lies between \(j^{-2}M_j\) and \(M_j\) for all sufficiently large \(j\). Their exponents therefore equal \(D_j+O(\log j/j)\) at the **same** radii. The centered exponent at arbitrary radii is still bounded between the adjacent dyadic exponents up to (O(1/j)). For synchronization throughout an entire radius shell, use the same rank proof with a smaller fixed bin: for \(h\in[2^{-j-1},2^{-j}]\), both sides at \(h\) dominate their masses at \(2^{-j-1}\), but to compare to \(M(x,h)\) use a bin of length \(2^{-j-1}\) and the same conditional ranks in that bin. The centered mass at \(h\) lies in the union of that bin and its two neighbors on each side. Therefore, with exceptional probability at most \(5/K\), the comparison holds **simultaneously for every** \(h\) of the shell. Summing \(K=j^2\) proves that the exponent discrepancy is \(O(\log j/j)\) for all radii, giving exactly the same joint cluster set.

Neither conclusion applies automatically to exceptional rational targets or excludes the finite positive derivative asked about in Erdős #50.
