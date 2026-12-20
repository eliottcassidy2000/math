# Dropping flatness gives a factorial jet, not exponential thickening

The [sharp free rank of the mixed-characteristic length-one Witt jet](https://github.com/eliottcassidy2000/math/commit/7862de11b18a3105e5191e32d2ab9d516d02d7e8) grows exponentially with precision. If flatness is not required, there is a unique **smallest** quotient retaining the same named evaluations and the actual coefficient probes. Its whole local algebra is a weighted jet with factorial precision. This holds for any fixed number \(d\) of *independent length-one additive lanes*, not for a coupled higher Witt lane.

Write \(R=W(\mathbb F_q)/p^N\), \(P=p^{r-1}\), and retain the coordinate Hasse probes of orders \(1,p,\ldots,P\) in every coordinate of \(R[\mathbf X]\), together with evaluation at the \(q^d\) Teichmüller nodes. For a multi-degree \(\alpha\), set
\[
 w(\alpha)=\sum_{i=1}^d v_p\!\left(\left\lfloor\alpha_i/P\right\rfloor!\right).
\]
At every named node the local coefficient slot at \(\alpha\) is exactly \(R/(p^{(N-w(\alpha))_+})\). A positive exponent is its precision, and exponent zero means the zero slot. Multiplication is that of the Taylor polynomial followed by the indicated coefficient reductions. The common kernel maps isomorphically to the point functions \(R^{q^d}\). In particular the extra evaluation-zero torsion in the minimum *free* jet is killed by the minimum *nonflat* quotient, without changing the retained probes.

## The largest stable ideal is an observation kernel

Call a word any composition of the retained operators, including the empty word. Define \(I\) by requiring that every word applied to a polynomial vanish at every node. Any stable ideal compatible with the evaluations lies inside \(I\), and \(I\) is stable by definition. For the ideal property, note first that every coordinate \(D_j\) for \(0\le j\le P\) is in the generated operator algebra. For the intermediate orders this follows from the base-\(p\) digits: composing the digit-sized powers with those multiplicities gives \(D_j\) times a multinomial coefficient prime to \(p\). The product rule for each generator expands a word applied to \(fg\) into a sum of products, with the factor coming from \(f\) obtained by compositions of these allowed lower orders. If \(f\in I\) that factor vanishes at each node. Hence \(I\) is an ideal and its quotient is the smallest one in the precise sense of factoring every compatible stable quotient.

## The factorial weight

In one coordinate, a word with total order \(e\) and multiplicities \(n_0,\dots,n_{r-1}\) of the powers \(p^j\) has multinomial coefficient \(e!/\prod_j(p^j!)^{n_j}\) multiplying \(D_e\). Its valuation is \((\sum_j n_j-s_p(e))/(p-1)\), where \(s_p\) is digit sum. To minimize the number of parts, replace \(p\) copies of a smaller permitted power by the next power whenever possible. The unique reduced decomposition for \(e=P b+c,\ 0\le c<P\), uses \(b\) top powers and the digits of \(c\). Thus the minimum valuation is \((b-s_p(b))/(p-1)=v_p(b!)\). Independent coordinates add the minima. Evaluating a word of total order \(\alpha\) at a node reads precisely the corresponding Taylor coefficient times its multinomial scalar. The ideal is therefore given by \(p^{w(\alpha)}[\mathbf T^\alpha]f(\mathbf a+\mathbf T)=0\) at every node.

These tests constrain only finitely many slots. Choose a cutoff \(L\) with \(v_p(\lfloor L/P\rfloor!)\ge N\). At a node, every monomial with some coordinate exponent \(\ge L\) is already unrestricted, and all jets truncated there at exponent \(L\) can be independently prescribed by CRT, since distinct Teichmüller nodes differ by a unit in some coordinate. This proves the claimed direct product of local weighted jets. A class in the joint kernel whose evaluations are zero is killed by every observation (the nonempty words factor through a retained operator), hence is zero. Conversely prescribe a constant Taylor jet at each node; stable coordinate differentiation of the constant jets is zero (equivalently all nonempty-word observations vanish). Thus the kernel is exactly \(R^{q^d}\).

## Size and example

The exact \(R\)-module composition length is
\[
 q^d P^d\sum_{b\in\mathbb Z_{\ge0}^d}
   \left(N-\sum_i v_p(b_i!)\right)_+.
\]
For fixed \(p,q,r,d\) and \(N\to\infty\), this is
\[
 \frac{q^d(P(p-1))^d}{(d+1)!}N^{d+1}+O_{p,q,r,d}(N^d\log(N+2)).
\]
Indeed nonzero summands have \(b_i=O_p(N)\), and \(v_p(b!)=b/(p-1)+O_p(\log(b+2))\); the leading term is the weighted integral over the \(d\)-simplex, and integer boxes at its boundary contribute \(O(N^d)\) to the sum for the linear model. For \(q=4,p=2,N=2,r=1,d=1\), each node has slots \(R,R,R/2,R/2\) in degrees \(0,1,2,3\). Total length is 24 rather than the minimum free jet's 32. The common point kernel still has rank four over \(R\), with no additional torsion.

## Atlas transfers

- [Marked Newton lattices](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguish the measured coefficient from the factorial loss that precedes it. The factorial here counts all words realizing a given order, not just the order on its own.
- [Residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests reducing small parts into the next scale. Here that step minimizes the multinomial valuation and leaves the digit-sum correction.
- [The finite-witness versus integral-carry comparison](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d) retains the smallest exact obstruction rather than an aggregate dimension. Here the observation kernel singles out precisely which coefficient digits may be erased.

This is a finite local model for the original additive probes, not a mixed-characteristic result for coupled higher Witt coordinates or a global descent theorem.
