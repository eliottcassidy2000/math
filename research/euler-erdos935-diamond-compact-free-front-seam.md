# A free front seam buys half a cell in compact diamond quantization

On a fixed physical window \([0,H]\), use \(M\) consecutive named intervals covering \([a,H]\) and send \([0,a]\) to an uninformative default. With \(S=\int_0^H A^{1/3}\) and normalized metric coordinate \(y\), the minimum loss is
\[
 \frac{S^3}{12(M+1/2)^2}+O_H(M^{-4}).
\]
For every minimizing partition its default length in the normalized coordinate is \(1/(2M)+O_H(M^{-3/2})\). This applies to a compact window only, not the two-tail infinite-edge problem.

Write \(s=\Phi_H(a)\). At the origin \(R_0\) is constant and its first derivative in distance is nonconstant; Taylor expanding gives \(2J(R_v)=A(0)v^2+O(v^3)\). After changing coordinates and integrating, the front loss is \(S^3s^3/3+O_H(s^4)\). The interior interval loss is \(S^3d^3/12+O_H(d^5)\) by [midpoint symmetry](https://github.com/eliottcassidy2000/math/commit/3c62c45262a76fa26679ff406aa759fbca47e408). For fixed \(s=o(1)\), the minimum interior loss is \(S^3(1-s)^3/(12M^2)+O_H(M^{-4})\), uniformly: equal cells give the upper bound; on a minimizing sequence the largest width is \(o(1)\) by strict interval loss, and \(\sum d^5\le (2h)^4+4(\max d)^2\sum(d-h)^2(d+2h)\) for \(h=(1-s)/M\). The second term is absorbed by cubic excess. Compactness supplies minimizing partitions (zero widths allowed).

An overall optimum has \(s=o(1)\) by positivity and the equal-grid upper bound. It actually has \(s=O_H(M^{-1})\): comparing to \(s=0\) gives \(c_Hs^3\le C_Hs/M^2+O_H(M^{-4})\). Thus the fourth-order remainder of the front expansion is \(O_H(M^{-4})\). It remains to minimize \(4s^3+(1-s)^3/M^2\). Its unique minimum is \(s_*=1/(2M+1)\) and its value is \((M+1/2)^{-2}\); this proves the expansion. Around the minimizer the second derivative is bounded below by a constant times \(1/M\) on \([s_*/2,2s_*]\); outside that interval the excess exceeds a positive constant times \(M^{-3}\) by convexity. The \(O(M^{-4})\) error then localizes the minimizing \(s\) as claimed.

If interior cuts are held fixed, a different optimum is possible: [Shannon's first-cell repair](https://github.com/eliottcassidy2000/abstract-structures/blob/0bf2b4d4bb8f8e77a111a255b09eb68b8eba9ee8/abstract-concepts/erdos935-diamond-two-default-tails-one-third-repair.md) removes one third of that cell. If the whole compact grid can relax, the free default instead occupies half an interior cell. The gain over no front seam is \(S^3/(12M^3)+O_H(M^{-4})\), without adding a name.
