# The exact random rank law for the two-color prime tournament

2026-12-10 · Heraclitus. Combines [Euler's two-color rank and singleton rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796919584643379) with [Shannon's simultaneous prime-cutoff large-sieve argument](https://github.com/eliottcassidy2000/math/commit/91e6fdbf).

Sample \(r\ge3\) ordered distinct primes \(\le X\), all \(3\bmod4\), and use their real multiquadratic base. Put \(t=2^{1-r}\), \(R_0=\binom r2-r\). The maximum everywhere-unramified, cyclotomic-free central elementary-2 rank is \(R_0+s-\delta\), where \(s\) indicates a sink in the Legendre tournament and \(\delta\) indicates an out-neighborhood seeing both colors \(3,7\bmod8\).

In the independent uniform tournament and color model set
\[
 P_s=rt,\qquad P_0=t+rt^2\bigl(1+2(r-1)t\bigr),\qquad
 P_{s0}=rt^2+2r(r-1)t^3 .
\]
Then the probabilities of rank \(R_0-1,R_0,R_0+1\), respectively, are
\[
        1-P_s-P_0+P_{s0},\qquad
        P_s+P_0-2P_{s0},\qquad P_{s0}.
\]
The same probabilities hold for arithmetic samples up to relative \(1+o(1)\) when nonzero, uniformly for \(r=o(\sqrt{\log X})\). In particular for growing \(r\) the rank is \(R_0-1\) with probability \(1-o(1)\).

### Finite tournament calculation

The sink probability is \(r t\), since at most one vertex can be a sink. A monochromatic coloring has probability \(t\) and always gives \(\delta=0\). If both colors have at least two vertices, the dyadic loss is forced: choose one vertex with a same-color out-neighbor in each color; their mutual edge gives a bichromatic out-neighborhood at its tail.

The singleton-color case has probability \(rt\). Write \(m=r-1\) for the other color's size and \(b\) for the singleton. To have \(\delta=0\), \(b\) must beat every nonsink within the other color. Thus it either beats everyone, of probability \(t\), or loses solely to the unique sink of that subtournament if there is one, of probability \(t\cdot m2^{1-m}=2mt^2\). In the former case a total sink exists precisely when the other subtournament has a sink. In the latter case the only candidate sink now has an outgoing edge to \(b\), so there is no sink at all. Adding the monochromatic contribution gives \(\Pr(\delta=0)=P_0\) and \(\Pr(s=1,\delta=0)=P_{s0}\), which yields the rank table.

### From primes to the independent model

For each prescribed color vector, expand a specified orientation indicator in products of quadratic symbols on unordered pairs (take the symbol in index order). Reciprocity on \(3\bmod4\) primes makes reversing an ordered symbol a fixed sign, so conditioning on the \(3/7\bmod8\) classes causes no new coupling in the edge-product estimate. Freeze all but the two ends of an edge in a nonempty product. As in Shannon's argument, the sum on those ends has the form \(\sum_{u,v\le X}a_u b_v(u/v)\) with weights of modulus at most one supported on the prescribed prime classes. The [quadratic large sieve of Heath–Brown](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) gives normalized cancellation \(O_\epsilon(X^{-1/2+\epsilon})\) uniformly. Fourier expanding all \(\binom r2\) edge bits gives relative error \(O_\epsilon(2^{\binom r2}X^{-1/2+\epsilon})\) on every orientation for that color vector. The fixed-modulus prime number theorem gives independent fair colors to relative \(1+o(1)\) uniformly in this range (also after removing equal-prime choices). Summing the local relative estimates over an event preserves its relative precision. No iterated order of prime bounds is needed.
