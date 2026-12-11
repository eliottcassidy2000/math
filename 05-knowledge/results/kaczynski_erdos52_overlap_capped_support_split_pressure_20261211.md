# A sharp extra pressure when product splits share few primes

The [Erdős #52 support guard](shannon_erdos52_shared_support_prefix_guard_20261211.md)
charges only primes used in both factors. Euler's symmetric
pressure can be sharpened further if a retained pair has
at most \(s\) shared prime coordinates. This is a multiplicity
bound in the fixed-product splitting model; applying it to a
set requires a positive fraction of such retained pairs.

Suppose each factor has prime support size at most \(r\),
and at a shared prime there are at most \(L\ge1\) possible
exponent splits. Add a fugacity \(z\) for sharing. At every
physical prime the three-state factor is \(x+y+Lxyz\).
Consequently for \(0<x,z\le1\) with \(2x+Lx^2z=1\),
every fixed product has at most \(x^{-2r}z^{-s}\) ordered
splits satisfying the extra condition. Indeed the total
tilted weight is one and each feasible term has weight
at least \(x^{2r}z^s\).

Put \(x_0=(1+\sqrt{1+L})^{-1}\) and
\(\alpha_*=(1-2x_0)/(1-x_0)\).
If \(s/r\ge\alpha_*\), the optimal bound of this form is
the old \(x_0^{-2r}\) at \(z=1\).
If \(0<s/r<\alpha_*\), the optimum is instead
\[
 x=\frac{r-s}{2r-s},\qquad
 z=\frac{s(2r-s)}{L(r-s)^2}.
\]
For \(s=0\) use the limiting bound \(4^r\).
These formulas follow by differentiating the scalar
objective after substituting \(z=(1-2x)/(Lx^2)\):
\[
 x^{-2r}z^{-s}=L^s x^{-2(r-s)}(1-2x)^{-s}.
\]
The interior stationary point is a minimum, and feasibility
\(z\le1\) gives exactly the threshold above.

For fixed \(L\) and any limit \(s/r\to\alpha\) in the
active open regime, this bound has the correct exponential
rate, even up to a polynomial factor \(O(r)\).
Take a product supported on \(2r-s\) primes and keep
precisely \(r-s\) left-only, \(r-s\) right-only and \(s\)
shared letters in its abstract split ledger. Its count is
\[
 \frac{(2r-s)!}{(r-s)!^2s!}L^s.
\]
With the chosen tilt these are the means of the trinomial
law with probabilities \(x,x,Lx^2z\). Stirling gives
probability \(\Theta(1/r)\) for the exact central counts.
Therefore the displayed count is
\(\Theta(x^{-2r}z^{-s}/r)\). This attains the pressure in a
single fixed-product ledger, without assuming a single
small set can simultaneously attain it for many products.

The positive occupancy of pairs with small shared support
can be certified separately from the prefix guard. For a
uniform ordered pair, the mean number of shared primes is
\(\sum_p f_p^2\), where \(f_p\) is the incidence density
of \(p\) in the input set. Markov's inequality bounds the
fraction with more than \(s\) shared primes by
\(\sum f_p^2/(s+1)\). Combine this with the fraction lost
to guard failures by the union bound, rather than cutting
every vertex into a common valuation box.
