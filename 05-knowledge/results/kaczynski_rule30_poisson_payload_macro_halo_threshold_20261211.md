# How much independent input context can the marked Rule 30 limit carry?

Extend the [marked ambiguity lifetime law](https://github.com/eliottcassidy2000/math/commit/5a88c79f9591012af9760b128c80488bf87049bb).
At each ambiguity location \(r\) at depth \(w\), attach three
marks: its geometric remaining lifetime, the whole original
\(w\)-bit free parity row, and the next \(L\) input bits
\(x_{r+1},\ldots,x_{r+L}\) to its right (the right halo).
At a given site, conditional on ambiguity, all three marks
are independent, with the two words uniformly distributed.

Let \(n\) consecutive endpoints be observed and
\(\lambda=n2^{-w}\) stay bounded. The total variation distance
to independent Poisson locations with independent marks of
these laws is
\[
  O_\lambda(w^{-1}+L2^{-w}).
\]
Conversely if \(\lambda\to\lambda_0>0\) and \(L2^{-w}\) does **not**
tend to zero, these independently marked Poisson approximations
do not converge in total variation. Thus an independent payload
can grow almost to the spacing between rare events, but not
reach that spacing. The threshold is about independent marks;
the observed location/lifetime process still has its Poisson law.

**Upper bound.** Conditional on ambiguity, its free row is
uniform by triangular gate pivots. The new left pivots give
the geometric lifetime, independently of that row. The right
halo is disjoint from all these input bits. Truncate additional
depth at \(K=\lceil\log_2(w+2)\rceil\), losing only
\(O(\lambda 2^{-K})\), in both the input process and the
independently marked target. The resulting single-site marks
have input windows of length at most \(2(w+K+2)+L\). Use the
[local-dependence point-process bound](https://doi.org/10.1214/aop/1176991491)
on the indicator for each site and each possible mark. At the
same site the indicators are mutually exclusive. At distinct
sites, summing over labels recovers at most their unmarked
joint ambiguity probability, with **no** loss in the number
of mark labels. For separations below \(2w\) these sum to
\(O(\lambda/w+\lambda w2^{-w})\) by the all-lag pulse law with
the fresh-pivot factor. At larger overlapping mark-window
separations the base ambiguity events are already independent,
so the remaining cost and the product-mean term are
\(O(\lambda(w+K+L)2^{-w})\). This proves the bound.

**Lower bound at macroscopic halos.** Along a subsequence let
\(L2^{-w}\ge\eta>0\). Restrict to an interval of
\(\min(\lfloor L/2\rfloor,\lfloor n/2\rfloor)\) endpoints.
By the unmarked Poisson theorem, with probability bounded below
two distinct ambiguity locations occur there. Any two such
locations have overlapping right halos of length at least
\(L/2\), and the overlapping strings agree exactly after the
known shift. Consider the event that some distinct pair in
that interval exhibits this agreement. It has probability
bounded below for the true process. Under the independently
marked Poisson law, its probability is at most the expected
number of such pairs times \(2^{-\lfloor L/2\rfloor}\), which
tends to zero. This gives a positive TV lower bound along
the subsequence. The obstruction is the actual common input
word, not an excess of ambiguity-location collisions.
