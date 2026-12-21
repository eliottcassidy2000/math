# All binary crown count pivots without elimination

**PROVED (finite count tensor).** At an even palette \(m\ge4\), for every width \(K\) and allowance \(0\le t<K\), the count rank modulo 2 has an elimination-free digit recursion. It computes the entire Ferrers pivot profile, retaining both the first output positions and the last input positions. This resolves binary segments of arbitrary length in [the borrow-reset product theorem](https://github.com/eliottcassidy2000/math/blob/f7cb8b48aec96b95fdb1dc4eb5c8479a5f645f3a/research/lagrange-gilbreath-crown-count-borrow-reset-pivot-product.md); above two digits it does not require every segment to have length one.

Write \(C=K-1-t\). Read bit pairs \((t_i,C_i)\) from low to high, with length that of \(t\) (one bit is enough for \(t=0\)). Cut a segment after each pair \(11\). For open segments initialize \(h=1,\ E=R=\varnothing\). For a pair \(00\) or \(11\), make the simultaneous replacement
\[
 E\ \leftarrow\ E\cup \bigl(h+(\{0,\ldots,h-1\}\setminus R)\bigr),\qquad
 R\ \leftarrow\ (\{0,\ldots,h-1\}\setminus E)\cup(h+R).
\]
For a pair \(01\) or \(10\) put \(E\leftarrow h+E\) and leave \(R\) unchanged. Double \(h\) after each pair. Emit \(E\) at a \(11\) cut, then start the next segment fresh. The terminal segment, if any, instead emits **all** local indices. Concatenate the emitted pivot indices as marked binary blocks, using their original bit positions. Call the resulting global set \(S\).

If \(H\) is the first power of two larger than \(t\) (or \(H=2\) for a one-bit convention at \(t=0\)), degree \(n\) contributes
\[
 \left\lfloor n/H\right\rfloor|S|+
 |\{s\in S:s\le n\bmod H\}|.
\]
Multiply by \(\binom{K-n+m-3}{m-3}\) and sum over \(n=0,\ldots,K\). The marked outputs can also be counted without enumerating \(S\): in each segment, a bit chooses one half and at most one of \(E,R\) or its complement on the remaining lower bits; for a prefix count add the cardinality of a skipped lower half if present. These cardinalities are obtained in the same recursion. The concatenation is a product of segment digit tests, so the profile admits a standard lexicographic product count.

## Proof

In the square-zero digit algebra, use [Weil's transfer](https://github.com/eliottcassidy2000/math/blob/53e2f5abdd8b33bc4db5c42853fc7a2b95961ce4/research/weil-gilbreath-crown-count-rank-entire-two-digit-band.md). Write \(P,Q\) for the coefficients of outgoing state zero and one after a prefix of a segment, starting with \(P=1,Q=0\). Before a reset, \(P\) has constant coefficient one, and \(Q\) zero, because with no selected digits there is no borrow and the prefix excludes \(11\). Set \(f=Q/P\); then \(f^2=0\). For new bit variable \(X\), the three nonreset pairs transform \(f\) by:
\[
 00:\ X+(1+X)f;\qquad 01:\ Xf;\qquad 10:\ Xf.
\]
For \(10\), the formal ratio \(Xf/(1+X+f)\) equals \(Xf\) since \(X^2=f^2=0\). For \(00\), multiplication by the unit \(1+f\) converts the expression into \(X+f\). At \(11\) the output is \(XP+Q=P(X+f)\) and the outgoing borrowed state vanishes. The same \(X+f\) pivot law thus serves both as an internal update (\(00\)) and as a bridge (\(11\)). A terminal segment with no reset keeps a unit as its accepted polynomial.

Represent multiplication by \(f\) as \(F\) in increasing digit order. Let \(E\) be the leading-position set of its image, \(R\) be its independent input columns found in **decreasing** order. Multiplying the polynomial by a unit does not change either set: its multiplication matrix acts triangularly with nonzero diagonal on output, and invertibly on column dependencies. Multiplying by \(Xf\) moves the image to the upper output half but keeps the same low-half contributing columns. For \(X+f\), the matrix in halves is \(\left(\begin{smallmatrix}F&0\\I&F\end{smallmatrix}\right)\). Since \(F^2=0\), its image is the graph \(\{(Fv,v)\}\). The lower-half pivots are \(E\); the upper-half pivots are the leading positions of \(\ker F\), namely the complement of \(R\) because a kernel vector with first index \(j\) exists iff column \(j\) is in the span of the later columns. For reverse columns, the high-half set is \(h+R\). Including low-half columns from \(j\) to \(h-1\) expands the graph's parameter space to \(\operatorname{im}F+\operatorname{span}\{e_j,\ldots,e_{h-1}\}\), of dimension \(h-j+|\{e\in E:e<j\}|\). Thus the low-half reverse set is the complement of \(E\), completing the recursion. The reset product theorem places these marked segment pivots into the Ferrers cutoff, and the standard shear-degree multiplicities give the count rank formula.

## Exact checks

Compared with direct binary column elimination of the unsegmented multiplier in 1,950 cases: every \((t,C)\) below \(2^d\) at \(d=1,\ldots,5\), and those satisfying \(31t+13C\equiv0\pmod7\) at \(d=6\). The unsegmented coefficient at digit index \(j\) was independently formed as the indicator of \(j\le t\) and \((t-j)\mathbin{\&} C=0\). For instance at \(m=4,K=47,t=28\), \(S=\{15,17,18,\ldots,31\}\), and the full rank is 5,202. The two-direction bookkeeping is a binary Pascal companion to the forward-only digit cut: the unseen later-column dependencies determine which new leading indices become visible. This says nothing yet about which tapes are realized by consecutive primes.
