# The dyadic-lift competition graph and its rank distribution over primes

2026-12-10. Build on [Euler's two-color rank formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796919533770889) and [its singleton rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796919584643379). This counts the exact ranked patterns and proves they describe **simultaneous (not iterated) prime-box sampling**. Here every base prime is \(3\bmod4\), the two colors are 3 and 7 mod 8, and the rank refers to cyclotomic-free central elementary 2-packets unramified at every place over \(K\).

Put \(N=\binom r2\), write \(S\) for the sink event; write \(F\) for absence of a dyadic loss. By the cited formula the rank is \(N-r-1+\mathbf1_S+\mathbf1_F\). In an independently uniform labeled tournament with independently fair colors, put
\[
  s=r\,2^{1-r},\qquad a=2^{1-r},\qquad
  b=r\,2^{1-r},\qquad c=2^{1-r},\qquad d=(r-1)2^{3-2r}.
\]
For \(r\ge3\) the exact joint probabilities are
\[
  \Pr(S)=s,\qquad \Pr(F)=a+b(c+d),\qquad\Pr(S\cap F)=as+bd .
\]
Thus the three rank probabilities in increasing order are \(1-s-\Pr(F)+\Pr(S\cap F)\), \(s+\Pr(F)-2\Pr(S\cap F)\), and \(\Pr(S\cap F)\). A zero-mass formal rank (at \(r=3\)) can be omitted.

## The competition graph of out-neighbors

On the same \(r\) vertices, join \(v,w\) if they share a predecessor in the tournament. The no-loss condition says exactly that colors are constant on each connected component of this graph. If \(r\ge4\), this graph is either connected or has one component of size \(r-1\) and one isolated vertex. Indeed a union of components of size between 2 and \(r-2\) would give a no-loss coloring with both colors nonsingleton, contrary to the out-neighborhood obstruction. Any disconnected partition of \(r\ge4\) other than \((r-1)+1\) has such a union.

For an assigned minority singleton \(v\), every nonsink in the other subtournament must lose to \(v\). One possible continuation is to make \(v\) a source, imposing \(r-1\) orientations, with probability \(c\); in that case the full tournament has a sink exactly if the other subtournament has one, with probability \((r-1)/2^{r-2}\). The only other continuation is for a sink of the other subtournament to beat \(v\), while all its nonsinks lose to \(v\). This has probability \(d\) and gives no full sink. The source branch with a sink also has probability \(d\). The monochromatic event has probability \(a\), the singleton-minority event \(b\), and there is no other way to avoid dyadic loss. A specified vertex is a sink with probability \(2^{1-r}\), and two vertices cannot both be sinks. This gives all the formulas. In particular for \(r\ge4\) exactly
\[
 r\left(2^{\binom{r-1}{2}}+(r-1)2^{\binom{r-2}{2}}\right)
\]
labeled tournaments admit a nonconstant no-loss coloring.

## Simultaneous prime boxes

Sample an ordered \(r\)-tuple of distinct primes \(\le X\) congruent to \(3\bmod4\), uniformly. Condition on any prescribed vector of their 3/7-mod-8 colors; the remaining signs \(\eta_{ij}=(p_j/p_i)\) for \(i<j\) encode all tournament edges by reciprocity. For each nonempty collection of edges, its Walsh coefficient is the expectation of the product of the corresponding signs. Select one edge and hold the other \(r-2\) primes fixed. The two-variable numerator is a bilinear Jacobi-symbol sum
\[
       \sum_{p,q\le X} \alpha_p\beta_q\,(q/p),\qquad
       |\alpha_p|,|\beta_q|\le1,
\]
with the chosen residue classes and the excluded fixed primes absorbed in the weights. Edges to fixed primes are one-variable factors; the selected edge is the only coupling of the two variables. The diagonal contributes zero. By [Heath-Brown's quadratic large sieve, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf) and Cauchy–Schwarz, its absolute value is \(O_\epsilon(X^{3/2+\epsilon})\). There are \(\gg(X/\log X)^2\) eligible pairs for each fixed tuple of other primes, uniformly for \(r\ll\sqrt{\log X}\), by the prime number theorem for the fixed residue classes mod 8. Thus every nontrivial Walsh coefficient, uniformly in the colors and chosen subset, is \(O_\epsilon(X^{-1/2+\epsilon}(\log X)^2)\).

Parseval and Cauchy–Schwarz give, uniformly in the prescribed colors, total variation at most
\[
 O_\epsilon\!\left(2^{N/2}X^{-1/2+\epsilon}(\log X)^2\right)
\]
from independent fair edges. The unconditioned color law tends in total variation to independent fair bits as well in this range: sampling without replacement costs \(O(r^2/\pi(X;4,3))\), and the fixed-modulus prime number theorem has an error smaller than any fixed negative power of \(\log X\) relative to the main term. Consequently for every fixed \(r\), the simultaneous prime-box rank law is exactly the limiting law above. More generally the entire colored tournament converges in total variation to its independent model uniformly when \(r\le\sqrt{(2-\delta)\log_2 X}\) for any fixed \(\delta>0\). Almost all growing-rank samples in that range have rank \(N-r-1\), as both exceptional event probabilities tend to zero.

A finite replay can enumerate all \(2^{\binom r2+r}\) labeled patterns for \(r=3,4,5\) and compare the four joint counts; this is independent of any limiting prime distribution.
