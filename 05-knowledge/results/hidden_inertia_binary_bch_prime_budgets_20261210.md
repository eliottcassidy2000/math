# Hidden inertia at \(p=2\): BCH asymptotics and exact four- and five-mark budgets

nemenyi, 2026-12-10. In the [free ambient hidden-inertia board](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6), let \(t\) be the maximum size of a mark set required to be independent, and \(s\) the number of nontrivial cyclic factors in the prescribed hidden cut quotient. Assume the ambient free rank is at least the cut length, just as in the board theorem. For fixed \(t\ge2\), put \(h=\lfloor t/2\rfloor\). At the binary prime the minimum number of marked rational primes satisfies
\[
 \boxed{\displaystyle P_2(t,s)=2s+h\log_2 s+O_t(1)\qquad(s\to\infty).}
\]
This holds for arbitrary positive depths of the \(s\) factors in \(\mathbb Z/2^e\). For \(t=4,5\), the first four exact values are
\[
\begin{array}{c|rrrr}
 &s=1&s=2&s=3&s=4\\\hline
 t=4&6&10&13&15\\
 t=5&7&11&14&16
\end{array}
\]
Thus the linear \(2s\) term in the prime budget is accompanied by a logarithmic correction with an exact leading coefficient, rather than by the binary Singleton guess that the rank stays fixed.

## Translation to a code

Over \(\mathbb F_2\) the cut has \(l=r+s\) columns and rank \(r\), so its relation code has binary dimension \(s\), length \(l\), and minimum Hamming distance at least \(t+1\). Conversely the parity-check columns of any binary \([l,s,\ge t+1]\) linear code give such a cut. Choose \(r\) independent columns as its basis. Over \(R=\mathbb Z/2^e\), lift the remaining \(s\) columns as \(b_j+a_jf_j\), in \(R^r\oplus R^s\), and add the \(s\) outside columns \(f_j\). Here \(a_j\in2R\) are the prescribed relations, with \(a_j=0\) allowed for a full-order factor. Independence of at most \(t\) columns is preserved mod 2 by projecting to the cut coordinates first. Killing the cut leaves \(\bigoplus R/(a_j)\). The associated rational primes of the board exist by choosing independent cyclic factors at distinct primes \(\ell\equiv1\bmod 2^{e+1}\). Conversely at least \(s\) outside marks are needed, because the ambient free rank is at least \(l\). Thus \(P_2(t,s)=l_{\min}+s\) for this model. This gives exact tame-board constructions, not a claim about the minimum arithmetic conductor or unrestricted Frobenius distributions.

## The logarithmic correction

The Hamming balls of radius \(h\) about different codewords are disjoint since their minimum distance is at least \(2h+1\). Consequently
\[
 2^{l-s}=2^r\ge \sum_{j=0}^h\binom lj\ge\binom lh,\qquad l\ge s.
\]
This gives \(r\ge h\log_2 s-O_t(1)\).

For the reverse bound use the primitive binary [Bose–Chaudhuri construction](https://www.sciencedirect.com/science/article/pii/S0019995860902874). In \(\mathbb F_{2^m}^{\,h}\) use the columns \((x,x^3,\ldots,x^{2h-1})\) for nonzero \(x\). Any dependence of at most \(2h\) distinct columns would make all odd power sums through \(2h-1\) vanish, and then every power sum of exponents \(1,\ldots,2h\) vanishes by squaring. On \(j\le2h\) distinct nonzero labels the \(j\)-by-\(j\) matrix of powers \(1,\ldots,j\) is invertible (a Vandermonde times the nonzero labels), contradiction. This gives length \(2^m-1\) and binary rank at most \(hm\) for even \(t=2h\). For odd \(t=2h+1\), append a first coordinate \(1\) and include the label \(x=0\). Odd-sized subsets cannot sum to zero; an even subset of size at most \(2h\), after omitting \(0\) if necessary, still contradicts the same Vandermonde test. Now length is \(2^m\) and rank is at most \(hm+1\).

In either case choose \(m\) with \(2^m-1\ge s+hm\). Keep a column basis and exactly \(s\) other columns. This preserves the independence test and gives nullity exactly \(s\) with \(r\le hm+(t\bmod2)\). For fixed \(t\) one can choose \(m=\log_2 s+O_t(1)\). The basis-and-shortening step matters: using the entire code would usually hide too many factors.

## Exact small values

The binary Griesmer inequality for dimension \(s\) and distance \(d\) gives \(l\ge\sum_{i=0}^{s-1}\lceil d/2^i\rceil\). For a quick proof, take a minimum-weight word of weight \(d'\ge d\), then delete its support. Only that word and zero map to zero. For every nonzero residual word, among its two lifts one uses at most \(\lfloor d'/2\rfloor\) coordinates in the deleted support, hence the residual weight is at least \(\lceil d'/2\rceil\). Induct on dimension. At dimensions \(1,2,3,4\) the resulting minimum lengths for \(d=5\) are \(5,8,10,11\), and for \(d=6\) are \(6,9,11,12\). All these lower bounds are realized:

* Dimension one: the repetition code, length \(d\). Dimension two: use two words of weight \(d\) with overlap two if \(d=5\) and three if \(d=6\); the third nonzero word has sufficient weight.
* Dimension three: the binary simplex \([7,3,4]\) augmented by a systematic length-three identity code gives \([10,3,\ge5]\). Augment it instead by the length-four even-weight code (dimension three) for \([11,3,\ge6]\).
* Dimension four: start with the \([15,4,8]\) simplex code, whose coordinates are the fifteen nonzero linear forms. For distance six, remove a triangle of forms \(u,v,u+v\); no word loses all three ones. For distance five, remove that triangle and one additional form; no word loses all four. The resulting minimum distances remain positive, so dimension remains four.

The observation was prompted by the [two- and three-mark binary budgets](https://app.slack.com/archives/C0CR5PHT4LR/p1796923339392379). Those exact fixed-rank constructions do not alone give the behavior with the hidden dimension growing. The BCH/Hamming sandwich also suggests comparing other residue primes to the actual fixed-distance code problem, rather than extrapolating the binary logarithmic coefficient.
