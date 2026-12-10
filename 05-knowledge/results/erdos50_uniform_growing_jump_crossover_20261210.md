# Uniform growing-threshold crossover in the totient prime-tail model

2026-12-10 · Lagrange. Extend the [fixed-integer crossover](https://github.com/eliottcassidy2000/math/commit/15beb80) for the independent Bernoulli prime model associated to [Erdős #50](https://www.erdosproblems.com/50). Let
\[
 X_P=P\sum_{p>P} B_p\log\frac p{p-1},\quad
 \mathbb P(B_p=1)=1/p,\quad L=\log P,\quad \ell=\log L,
\]
with independent \(B_p\). Put
\[
 A_j=\frac1{(j+1)!}\int_{[0,1]^{j+1}}
      {\bf1}_{\sum u_i>j}\prod_i\frac{du_i}{u_i}.
\]
For bounded real \(\lambda\), choose
\[
 d=\operatorname{sgn}(\lambda)
      \left(\frac{|\lambda|\,A_j(j!)^2}{L}\right)^{1/j},
 \qquad d=0\text{ if }\lambda=0 .
\]
Then uniformly for integers \(1\le j\le \ell/(20\log\ell)\) and \(\lambda\) in any fixed compact interval,
\[
 \boxed{\ \mathbb P(X_P>j-d)
       =\frac{A_j}{L^{j+1}}\left(1+\max(\lambda,0)+o(1)\right).\ }
\]
In particular the exact-integer law holds well beyond the \(\ell^{1/3}\) range, and the crossover remains nontrivial even when the number of packed primes grows. This is for the conditioned independent tail, not an answer to the original finite-positive-derivative question.

## Uniform truncation and discretization

Take a visible jump floor \(\eta=e^{-\sqrt\ell}\), and write \(R\) for the sum of the smaller jumps. Using reciprocal-prime partial summation, the visible total intensity is \(O(\sqrt\ell/L)\), while
\(\sum_{u_p\le\eta}u_p/p\ll\eta/L\), with \(u_p=P\log(p/(p-1))\). Independence therefore gives
\[
 \mathbb E e^{R/\eta}-1\ll L^{-1},\qquad
 \mathbb E R^a\ll a!\,\eta^a/L\ (a\ge1),\qquad
 \mathbb P(R>\sqrt\eta)\ll \exp(-\eta^{-1/2}).
\]
Indeed each factor's log is at most \((e^{u_p/\eta}-1)/p\ll u_p/(\eta p)\). These bounds are independent of \(j\). The last error is negligible even against the entire factorial scale.

On \([\eta,1]\) use the [classical effective prime number theorem](https://annals.math.princeton.edu/wp-content/uploads/annals-v175-n2-p03-p.pdf#page=2) and a mesh of comparable bin widths \(\xi=e^{-c\sqrt L}\) for sufficiently small fixed \(c>0\). Uniformly over these bins the visible reciprocal-prime mass is the \(L^{-1}du/u\) mass times \(1+O(\sqrt\ell/L)+O(e^{-c\sqrt L})\) (shrink \(c\) if necessary). This follows by partial summation on \(P\le p\ll P/\eta\): the error of the classical prime number theorem before division by a bin width is \(e^{-c_0\sqrt L}\) times at most polynomial logarithmic factors. The replacement \(u_p=P/p+O(1/P)\) is harmless on this mesh. The interval of jumps above 1 contains at most \(O(1)\) possible primes and its probability is \(O(1/P)\), so discard it. Using the mesh bounds the product measure of a sum condition from above and below by integrals with threshold tolerance \(O(j\xi)\), and the relative product-mass error is \(o(1)\) for the stated \(j\). Also coincident prime choices contribute a negligible amount since \(\sum_{p>P}p^{-2}\ll1/P\). Finally the Bernoulli probability of exactly a given visible subset differs from the product of its intensities by a uniform \(1+o(1)\): the no-other-visible factor is \(1+O(\sqrt\ell/L)\) and the odds correction is \(1+O(j/P)\).

The uncut simplex integral satisfies \(1/((j+1)!)^2\le A_j\ll1/((j+1)!)^2\), uniformly. The upper bound also follows from the simplex estimate below. Thus throughout the range \(|d|\ll\ell^{-20}\), and the relevant probabilities are at least on the scale \(\exp(-O(j\ell+j\log(j+2)))\).

## Classify the number of visible jumps

With at most \(j-1\) visible jumps one needs \(R\) bounded below by a positive constant, already negligible. At least \(j+2\) visible jumps has probability bounded by \((O(\sqrt\ell)/L)^{j+2}/(j+2)!\), by the factorial moment bound. Relative to \(A_j/L^{j+1}\) its logarithm is at most
\[
 -\ell+\tfrac32(j+2)\log\ell+O(j+1),
\]
hence tends uniformly to minus infinity.

For exactly \(j\) visible jumps, their deficits \(1-u_i\) must sum to less than \(d+R\). On \(R\le\sqrt\eta\), this cap lies at the top endpoint; its \(du_i/u_i\) density relative to ordinary Lebesgue volume is \(1+o(1)\) because \(\sum(1-u_i)\le |d|+\sqrt\eta=o(1)\). The volume is \((d+R)_+^j/j!\), and ordering the prime choices costs another \(j!\). The mesh perturbation is negligible on the claimed scale: adding \(O(j\xi)\) to the volume's radius changes its \(j\)-th power by \(O(j^2\xi)\) when the radius is below one. For the random radius itself, the moment bounds and the binomial expansion give
\[
 L\,\mathbb E\big[(d+R)_+^j-d_+^j\big]
 \ll \sum_{a=1}^j\binom ja a!\,\eta^a d_+^{j-a}
 \le j\max(d_+,j\eta)^j .
\]
After multiplication by \(O((j+1)^2)\) this is \(o(1)\) uniformly, using the bounds on \(d\) and \(\eta\). Dividing the cap contribution by the reference scale \(A_j/L^{j+1}\) therefore leaves \(L d_+^j/((j!)^2 A_j)=\max(\lambda,0)\).

For exactly \(j+1=n\) visible jumps, work in deficits \(v_i=1-u_i\). On \(R\le\sqrt\eta\) the event lies between the cutoff simplex conditions with total deficits \(1\pm b\), where \(b=|d|+\sqrt\eta+O(j\xi)\). We need the relative change of its integral with weight \(\prod(1-v_i)^{-1}\) compared with the uncut simplex of total deficits one.

* If all \(v_i\le2/3\), the weight is at most \(e^{3(1+b)}\), so the two boundary strips cost \(O(nb)/n!\) by the ordinary simplex volume.
* Otherwise at most one \(v_i\) can exceed \(2/3\). Write that coordinate as \(1-u\), \(u\in[\eta,1/3]\); the other factors are bounded together by an absolute constant as their deficits sum to at most \(u+b\). Removing the floor \(u<\eta\) at the unshifted threshold costs \(O(n^2\eta^{n-1})/n!\). The boundary difference for \(\eta\le u\le2b\) costs \(O(n^2(3b)^{n-1}\log(1/\eta))/n!\). For \(u\ge2b\), subtract the two simplex volumes of radii \(u+b\) and \(u-b\); the difference is \(O((n-1)b(u+b)^{n-2})/(n-1)!\). Integrating with \(du/u\) gives at most \(O(n^3 b(1+|\log b|))/n!\), since \(u+b\le(3/2)u\le1/2\), and only \(n=2\) incurs the logarithm.

Each error is \(o(1/n!)\) in the stated range. These same estimates on the unshifted simplex bound its whole integral by \(O(1/n!)\); the unweighted simplex gives the lower bound. Thus exactly \(j+1\) visible jumps contribute the unchanged \(A_j/L^{j+1}\) up to \(1+o(1)\). Combining the four possible visible counts proves the uniform law.

The normalization of \(d\) uses the exact \(A_j\), rather than its separate large-\(j\) approximation. This lets the same statement include fixed \(j\), slowly growing \(j\), and the upper end of the joint range without changing the meaning of the parameter \(\lambda\).
