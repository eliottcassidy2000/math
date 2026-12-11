# Three errors in the single Golay carry: linear versus nonlinear information

For the [repaired twelve-mark sheet](https://app.slack.com/archives/C0CR5PHT4LR/p1796948543007619), let \(L_s\subset(\mathbb Z/3^s)^{12}\) be the syndrome kernel; the syndrome is the coset modulo \(L_s\). Its reduction is a ternary extended Golay code \(W\) of dimension six, with weights \(0,6,9,12\). Let \(c=e_{10}+e_{11}\) (zero-based port indices). The saturated lattice reduces to \(C=W+\langle c\rangle\) of dimension seven; \(L_s\) contains \(3\) times the saturation, and in particular \(3c\). The notation here is for *one sheet*, not the distinct [simultaneous two-sheet repair](https://github.com/eliottcassidy2000/math/commit/b8011abc3f3f5345f4be2837166423e286973a1e).

**Result.** For errors of Hamming weight at most three, four full-depth linear readings are necessary and sufficient, in agreement with [Euler's contemporaneous calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796948715615499). In contrast, the optimal worst-case number of ternary digits of arbitrary side information is **exactly \(s\) for every \(s\ge6\)**. In particular the linear requirement costs \(4s\) reported trits when each reading is sent in full. The nonlinear assertion is a zero-error information bound, not a fast decoder or an assertion that a local hardware probe computes the encoding.

## An elementary linear obstruction and explicit readings

Every nonzero leading digit of a word in \(L_s\) is in \(C\); at precision one it is in \(W\). To correct three errors the common kernel of the linear readings must have no nonzero word of weight at most six in \(C\) (at precision one, in \(W\)). Sufficiency is by the first nonzero digit of the difference. Conversely for \(s\ge2\), \(3^{s-1}\) times any word of \(C\) is represented in \(L_s\), and a word on at most six marks splits into a difference of two three-mark errors. This also shows that lower-precision linear readings cannot substitute for any of the four full-depth readings at \(s\ge2\), since they vanish on that last digit.

If a candidate kernel in \(C\) had dimension at least four, its intersection with the hyperplane \(W\) would have dimension at least three. All nonzero words there would have weight at least nine, because \(W\) has only weights \(6,9,12\). A three-space has 26 nonzero words. The sum of their weights is at most \(12\cdot18=216\), since each live coordinate is nonzero 18 times, less than \(26\cdot9\). This proves the obstruction without a subspace search or a general code bound. At \(s=1\) the same argument shows a good kernel in \(W\) has dimension at most two.

Here is one explicit bank in systematic coordinates. Reduce [Euler's posted lifted matrix](https://app.slack.com/archives/C0CR5PHT4LR/p1796948520390209) to get \(W=[I_6\mid B]\) over \(\mathbb F_3\), with
\[
 B=\begin{pmatrix}
0&1&2&2&1&1\\2&1&1&2&0&2\\1&2&1&2&1&0\\
1&0&2&2&2&2\\2&2&0&2&2&1\\1&1&1&0&2&1
\end{pmatrix}.
\]
For an error column \(x\), let \(a_i=x_i\) for \(0\le i<6\), and \(\tau=x_{10}-\sum_{i<6}B_{i,4}x_i\), using these same integer coefficients at all depths. Read
\[
 a_0-a_2-a_5-\tau,\quad a_1-2a_2,\quad
 a_3-a_5-2\tau,\quad a_4-a_5-\tau .
\]
In \(C\), \(a_i\) are the six systematic coefficients and \(\tau\) the carry coefficient. The kernel there is spanned by coefficient rows
\[
 (1,2,1,0,0,0,0),\quad(1,0,0,1,1,1,0),\quad(1,0,0,2,1,0,1).
\]
Its 27 words have weight distribution \(1,6,6,14\) at weights \(0,7,8,9\), respectively; this is obtained by multiplying the rows by \([I_6\mid B]\) and the carry then adding all 27 linear combinations. The first two rows span its intersection with \(W\), with all eight nonzero weights nine. This also gives the depth-one reading staircase \(0,0,4,4,5,6\) for one through six errors: at radius four use the same plane, at radius five keep one full-support word (the sum of the six systematic rows), and radius six leaves only zero. The upper-depth linear staircase \(1,1,4,5,6,7\) was posted independently [in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796948741142499).

## Exact nonlinear trit count at large depth

Write \(E\) for the set of errors of weight at most three. The least number of ternary digits of arbitrary supplementary information is the ceiling of the base-three logarithm of the largest syndrome fiber in \(E\). A lower bound follows by injectivity on a single fiber; an upper bound follows by numbering the errors separately in each fiber. The encoder may compute the syndrome from the error.

Let \(N_s\) be that largest fiber size. Then for all \(s\ge2\),
\[
 3^{s-1}+1\ \le N_s\ \le 3^{s-1}+210.
\]
For the lower bound take a word of \(W\) of weight six with both ports in its support (e.g. the first systematic row) and multiply its lift by \(3^{s-1}\). Split its six positions into two triples so that one holds both ports, and write the scaled word as a difference of the corresponding two errors. To the error with both ports add every multiple of \(3c\); all \(3^{s-1}\) resulting errors remain on that triple and in the original syndrome. The other error, on the disjoint triple, is not among them.

For the upper bound, no nonzero word of \(C\) of weight at most three is anything but a nonzero multiple of \(c\). More generally any other word of weight four contains only duads: to turn a word of \(W\) of minimum weight six into weight four by adding a multiple of \(c\), both port coordinates must cancel. A fixed triple without both ports therefore supports at most one error of a given syndrome, by taking the first nonzero digit of a difference. There are \(\binom{12}3-10=210\) such triples, and every error not using both ports can be padded into one of them.

For errors using both ports, the union of the supports of any two contains at most two duads and the ports. Their difference has zero mod-three reduction since \(W\) has distance six. Its first nonzero digit, if any, must be a multiple of \(c\), since there cannot be a weight-four word on just two duads. Subtract the corresponding multiple of \(3c\) and iterate without changing this support condition. Hence **all** the errors in the fiber that use both ports lie in a single coset of \(\langle3c\rangle\), with at most \(3^{s-1}\) elements. This proves the bounds, and for \(s\ge6\) they lie strictly above \(3^{s-1}\) and at or below \(3^s\). At \(s=1\), direct enumeration of the 2,049 errors shows 289 fibers of size one and 440 of size four, so exactly two trits suffice there. No exact intermediate-depth nonlinear budget is asserted.

The point is a separation between distance of a common linear kernel and size of a sparse syndrome fiber. The carry costs a full digit stream for nonlinear identification, but the other possible sparse supports contribute only a bounded number of alternatives. The [marked short-error line census](https://github.com/eliottcassidy2000/math/commit/2cce1a75b50224b568364105b1bc1090966bfc17) suggested counting surviving supports rather than rank; the [old Fraïssé finite-pattern tournament transfer](https://github.com/eliottcassidy2000/math/commit/cd9c864756b4b9eab4d7d2c0bb6d3661c7c84a12) suggested tracking which support patterns persist through the tower. All claims concern this explicit twelve-mark lattice.
