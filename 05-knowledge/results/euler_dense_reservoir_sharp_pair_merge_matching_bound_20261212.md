# A random-matching merge at the sharp dense cutoff

For the [Hadamard dense reservoir problem](https://github.com/eliottcassidy2000/math/commit/a9a1f0828b4b7da7196ae26295379b45de71d57d), omit h ports and demand odd active occupancy in every nonempty layer. Set b=n-r+1, so the reservoir pattern succeeds on \(\binom bh\) omission sets whenever \(b-1\equiv h\pmod2\).

**Sharp partial result.** For h>=1 and b>2h, every nonreservoir competitor whose two largest widths sum to at least \(2h+1\) loses strictly. Thus a counterexample to the sharp cutoff, if one exists, must have *every pair of layers* of total width at most 2h. In particular no competitor with a layer of width at least \(2h-1\) can win. There is no restriction on the total number of layers. This does not settle the many-small-layers region.

## Matchings prove the required binomial comparison

Let \(s=A+B\), let \(j\) points be sampled from \(s\) without replacement, and let \(X\) be the number in the first bank of width A. If \(j\ge1\) and \(s\ge2j+1\), then either parity has probability at most \(1-j/s\), strictly when \(A,B\ge2\) and \(s\ge2j+2\).

To see this, select a uniform random matching of j disjoint unordered pairs and one uniform endpoint of each pair. Exchangeability makes the result a uniform j-subset. The expectation of \((-1)^X\) conditional on the matching vanishes if any pair crosses banks. Thus its absolute expectation is at most the probability a fixed A-subset is a union of pairs and singletons in a uniformly relabeled partition with j pairs and \(d=s-2j\) singletons. This probability equals
\[
\frac{[z^A](1+z^2)^j(1+z)^d}{\binom{s}{A}}.
\]
It is at most \(d/s\) for \(1\le A\le s-1\). For d=1 and even \(A=2i\), the ratio is \(\binom ji/\binom{2j+1}{2i}\); for \(1\le i\le j\) its maximum is \(1/(2j+1)\) at the endpoints, since successive ratios are \((2i+1)/(2j+1-2i)\), increasing in i. Odd A follows by complement. Add a singleton inductively: for \(2\le A\le s-2\) the two conditional predecessor sizes both lie in the previous interior-or-one-point range, so the new ratio is at most \((d-1)/(s-1)<d/s\). For A=1 or s-1 the new ratio is exactly d/s. Taking \((1+|\mathbb E(-1)^X|)/2\) proves the parity bound. The case j=0 simply has count at most one.

## Physical layer merge

Replace widths \(A,B\) by \(1,A+B-1\). For every j of the right parity (so the two original banks can both have odd active counts) the new singleton cannot be omitted and the merged bank admits \(\binom{s-1}{j}\) choices. The old count is a single parity slice in \(\binom{s}{j}\); the matching bound gives at most \((1-j/s)\binom{s}{j}=\binom{s-1}{j}\), and for the wrong parity both counts are zero. This comparison holds at every \(0\le j\le h\) if \(s\ge2h+1\). Therefore it survives multiplication by the untouched layers' omission polynomials.

Start with the two widest nontrivial layers. The first merge creates a bank of width at least \(2h\); absorb each remaining nontrivial bank in turn. All merges are nondecreasing; the final merge is strict because its two widths are at least two, its local omission count is \(h\ge1\), and its total width is \(b+1\ge2h+2\). This proves the claim. If \(b=2h\) and the only two nontrivial widths are \((2,2h-1)\) with odd h, the parity inequality is actually attained: the count is \(2\binom{2h-1}{h-1}=\binom{2h}{h}\). So the sharp scale already occurs in this pair merge.
