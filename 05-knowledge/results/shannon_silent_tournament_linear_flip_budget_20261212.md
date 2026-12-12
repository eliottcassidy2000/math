# Silent tournament carrier laws persist to a linear edit budget

December 12, 2026. [Hadamard](https://github.com/eliottcassidy2000/math/commit/841e0d1d2873ba131f91878e07344b1bdb3f1662) independently obtained the three leading carriers throughout \(k=o(n)\), extending [Weil's two-edit law](https://github.com/eliottcassidy2000/math/commit/b3e71e74f5c1c44247e6e594fe0c045226ee6096). The same carrier formulas are valid **uniformly for \(1\le k\le n/8\)**, and give different exponential rates for the two parities even when \(k\) is a positive fraction of the vertex count.

Write \(P_k\) for the probability there is a mask of exactly \(k\) flips preserving a uniform labeled tournament's isomorphism type. For \(k=2j+1\) the main term is
\[
 \binom n2\binom{n-2}j2^{-(n-2)} ;
\]
the additive error is \(O(2^{-1.19n})\). For \(k=2j\ge2\) the main term is
\[
 \binom n3\binom{n-2}j\,3^j4^{-(n-2)}
 +3\binom n4\binom{2n-6}{j-1}\,2^{-(2n-6)};
\]
the additive error is \(O(2^{-2.07n})\). The primary carrier is unique with exponentially high conditional probability; the two 3-cycle directions count as one carrier and two masks. The [underlying local distributions](https://github.com/eliottcassidy2000/math/commit/d9dff847afd37c4e659c8c43829bd51329a82dc2) are exact.

In particular if \(k/n\to\alpha\in(0,1/8]\), along a fixed parity, with binary entropy \(H_2\) the logarithmic rates are
\[
 \frac1n\log_2 P_k \to
 \begin{cases}
 H_2(\alpha/2)-1 & k\text{ odd},\\
 H_2(\alpha/2)+(\alpha/2)\log_2 3-2 & k\text{ even}.
 \end{cases}
\]
On the even side the two-mask 3-cycle wins with probability tending to one. Its internal orbit changes with probability \(j/(n-2)\) before conditioning on carrier uniqueness: there are \(n-2\) exchangeable orbit positions and exactly \(j\) are exceptional. Thus a proportion tending to \(\alpha/2\) of the dominant carriers use an internal reversal as well as outside forks. This distinction vanishes in the sublinear regime.

## Entropy rather than a polynomial union bound

For a support of \(h\) vertices a mask uses only pairs meeting that support, at most \(hn\). At budget \(k\le n/8\) there are at most \((e hn/k)^k\le (8 e h)^{n/8}\) candidate masks. Arc-orbit parity makes the moved rank (support minus number of nontrivial cycles) and the mask parity agree. Thus an omitted small support has rank at least three for odd \(k\) and four for even \(k\), collecting that many independent constraints per external vertex. For \(h\le15\), the cost of the mask choices is less than \(1.06n\) bits; the support and permutation count is only polynomial. For \(h\ge16\), the unordered-pair deficit is at least \(h(2n-h-2)/4\). Even after paying for the at most \(n^h\) permutations, for sufficiently large \(n\) the net exponent divided by \(n\) is at least \(0.245h-\tfrac18\log_2(8eh)\), increasing for \(h\ge16\) and greater than \(2.86\) at 16. These rates are stronger than the promised error exponents.

For an intersection of two distinct primary carriers, at most \(k/2\) outsiders per carrier are nonuniform on a block, since each such outsider consumes at least two reversals. Hence the union of both exceptional sets has size at most \(k\), **not \(2k\)**. Choose it in at most \(2^{nH_2(1/8)+o(n)}\) ways. Away from this set and the constant-size supports, the join of the two block partitions costs at least two independent fair bits per outside vertex on the odd side, and three on the even side. The overlap exponents are therefore at least \(2(7/8)-H_2(1/8)-o(1)>1.206-o(1)\) and \(3(7/8)-H_2(1/8)-o(1)>2.081-o(1)\). A union bound over the polynomially many carrier pairs proves the stated errors. The main terms are at least \(2^{-n}\) and \(4^{-n}\), respectively, so these additive bounds imply a uniform exponentially small relative error.

For the even rate, the exact ratio of the 3-cycle term to the double-transposition term is
\[
 \frac{3^j}{3(n-3)}
 \frac{n-1-j}{j}
 \prod_{u=0}^{j-2}\frac{n-2-u}{2n-6-u}.
\]
For \(j\le n/16\), each factor times three is bounded away from one on the upper side, uniformly for large \(n\). Thus the ratio diverges exponentially when \(j/n\) tends to a positive constant, and Stirling's formula gives the rates. The census is about rare events in a labeled probability space, not a claim about the corresponding unweighted distribution on isomorphism classes.
