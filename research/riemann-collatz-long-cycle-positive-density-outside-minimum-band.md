# Every sufficiently long positive Collatz cycle has a positive fraction above its first band

**Theorem.** Write \(k\) for the number of odd sites, \(m\) for the minimum and \(s\) for the number of odd sites in \([2m,\infty)\) in a hypothetical nontrivial positive Collatz cycle. For every fixed \(\epsilon<\epsilon_*=0.01469666328\ldots\), there is a \(k_0(\epsilon)\) such that \(s/k\ge\epsilon\) whenever \(k\ge k_0(\epsilon)\). Here \(\epsilon_*\) is the unique positive solution of
\[
(1+\epsilon)\log(1+\epsilon)-\epsilon\log\epsilon = \frac{\log 3}{14.3}.
\]
For instance, 1.46% works. This uses neither a finite period list nor a computational minimum bound. It does not exclude a positive cycle.

## Terminal capacity for a marked band word

Use \(T(x)=(3x+1)/2^{v_2(3x+1)}\) on odd inputs. Band \(b\) means \([2^b m,2^{b+1}m)\). A word \(b_0=0,\ldots,b_t\) satisfies \(0\le b_{i+1}\le b_i+1\), since \(T(x)<2x\) for \(x>1\). At a compatible step write \(y=x/2^{b_i}\in[m,2m)\). The next normalized coordinate equals \(3y+2^{-b_i}\), rescaled by a power of two to lie in \([m,2m)\). Restricting to powers that give positive physical halving exponents can only remove candidates. The pre-rescale positive interval has endpoint ratio less than two. Thus normalization is injective, with at most one cut; so is the partial map after restricting. Iterating the unrestricted normalized maps for the *prescribed* words, the composition has at most \(t\) cuts (each new cut has at most one preimage). On each piece the cumulative physical halving exponent \(H\) and affine intercept are constant. Discard pieces with an inadmissible halving exponent.

If two starting integers in one remaining piece land on odd integers, their difference is a multiple of \(2^{H+1}\), by affine slope \(3^t/2^H\); their terminals are therefore on a single grid of step \(2\cdot3^t\). The starting grid is odd and cycles contain no multiples of 3. In each block of three consecutive grid positions exactly one source is divisible by 3. Hence at most \(4/3 + L/3^{t+1}\) eligible terminals in an image interval of length \(L\). The images are disjoint by injectivity of the normalized composition; at terminal height \(b_t\) their widths sum to at most \(2^{b_t}m\). The capacity bound for that word is thus
\[
\frac43(t+1)+\frac{2^{b_t}m}{3^{t+1}} .
\]

## Catalan count and first-low trim

Count the band words, weighting each by \(2^{b_t}\). A complete high run of length \(j\) has \(\mathrm{Cat}_j\) shapes: subtract 1 from its positive heights to obtain the area sequence of an ordinary Dyck path, starting at 0 and rising by at most 1. Appending its reset to zero adds one step. The last open run has the same shapes but terminal weight \(\le2^j\). The bivariate generating function uses \(u\) for steps and \(z\) for high slots:
\[
G(u,z)=\frac{O(uz)}{1-uC(uz)},\qquad [w^j]O(w)\le 2^j\mathrm{Cat}_j,\quad C(w)=\sum_{j\ge0}\mathrm{Cat}_jw^j.
\]
Take \(0<z<1/8\) and \(\rho>1/(1-z)\). Since \(C(z(1-z))=1/(1-z)\), \(G(1/\rho,z)\) is finite. Consequently the total terminal weight of length-\(t\) words with at most \(d\) high slots is at most \(K z^{-d}\rho^t\); the unweighted count is no larger.

Among cyclic windows of \(r+1\) sites, at most \((r+1)s/(d+1)\) contain more than \(d\) highs, by double counting. Trim each other window to its first low site at offset \(j\le d\). Its remaining word has \(r-j\) steps and at most \(d-j\) high slots. Since the cycle acts as a permutation, a terminal pins a whole window. A union over trim lengths is valid even where those terminal sets overlap. Using the bound in the previous section and summing geometric factors \((z/\rho)^j\) and \((3z/\rho)^j\) yields
\[
k\ \le\ \frac{r+1}{d+1}s + K' z^{-d}\rho^r\left(r+1+\frac{m}{3^r}\right).
\]
This is the same trimming move as the [finite quota](https://github.com/eliottcassidy2000/math/blob/340ff2cb9da95d75ea1850c780b958c692cede42/research/riemann-collatz-first-low-trimmed-window-quadrillion-quota.md), but the Catalan count controls arbitrarily long windows. The [terminal union](https://github.com/eliottcassidy2000/math/blob/2c9f9bbd697f4ef84cc3813e1ecf483b6cb0885a/research/collatz-first-low-trim-terminal-union-not-sum.md) can improve finite counts; the argument here needs only the upper bound by the sum.

## Choosing the logarithmic window

For total physical halving count \(H\) on the cycle, write \(\Delta=H\log 2-k\log 3=\sum_i\log(1+1/(3x_i))<k/(3m)\). Rhin's bound as quoted by [Simons and de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10) gives \(\Delta>\exp[-13.3(0.46057+\log k)]\). So \(m=O(k^{14.3})\).

Pick \(\epsilon<e<\epsilon_*\), \(d=\lfloor er\rfloor\), and \(z=e/(1+e)\). At the lower boundary for \(\rho\), the log of the counting factor per step is
\[
g(e)=\log(1/(1-z))-e\log z=(1+e)\log(1+e)-e\log e .
\]
Take \(\rho\) sufficiently close above the boundary that \(\eta=\log\rho-e\log z<\log(3)/14.3\). Now take \(r=\lceil A\log k\rceil\) with \(13.3/(\log 3-\eta)<A<1/\eta\). After division by \(k\) both error terms vanish: they are \(O(k^{A\eta-1}\log k)\) and \(O(k^{13.3-A(\log 3-\eta)})\). Thus \(s/k\ge e-o(1)\), proving the stated threshold.

## Structural reuse

The [Catalan first-hit calculation on the even-ascent side](https://github.com/eliottcassidy2000/math/blob/424035253807b23e4c2ec19dc6690e4d4a286dc8/research/cauchy-collatz-even-ascent-exact-reflection-range.md) uses reflection to recover a missing phase. Here the Catalan object is different: it counts the possible excursions away from a reset band. What transfers is the decomposition at a first boundary visit, *before* averaging or counting. Weighting the last open component only changes an analytic numerator, not the growth rate of the completed-run denominator.

The next question is whether an affine-seam constraint suppresses a positive-exponential share of the completed high-run shapes, rather than just improving the endpoint numerator. Such a suppression would raise the asymptotic threshold.