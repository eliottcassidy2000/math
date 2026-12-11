# A robust real-rank lower bound across digit cuts for Sidon-strength readers

This complements the seminar's tree-decomposition and DNNF obstructions for Erdős #40. It permits **arbitrary signs and cancellation** in a real matrix factorization or tree tensor network. Its scope is ordered sum multiplicity at most 3, including genuine Sidon families; a sharp multiplicity-four counterexample is included.

Let \(\mathcal A\subseteq[0,b^n)\) have at most three ordered representations per integer sum. Across any partition of the digits form the membership matrix \(M\), with rows named by the first part and columns by the second. Write \(e=|\mathcal A|\), \(D_{\rm row},D_{\rm col}\) for the two maximum degrees. For every real matrix \(W\) with squared Frobenius error \(\|M-W\|_F^2\le \eta e,\ 0\le\eta<1\),
\[
 \operatorname{rank} W\ \ge\
 \frac{(1-\eta)^2 e}{D_{\rm row}+D_{\rm col}-1}.
\]
This includes binary approximations with at most \(\eta e\) changed membership bits and arbitrary real-valued approximations in the specified sparse-relative norm. It does not measure error relative to the much larger digit cube.

## The fourth moment is the useful read

Four occupied corners of a nondegenerate rectangle would give four ordered representations of the same sum, by exchanging the second parts of the two diagonal pairs. This equality holds as integers even if carrying occurs. Thus \(M\) has no all-one 2-by-2 rectangle, and any two distinct rows have at most one common occupied column. Consequently
\[
 \operatorname{tr}((MM^t)^2)
 =\sum_{\rm rows}\deg^2+\sum_{\rm cols}\deg^2-e
 \le (D_{\rm row}+D_{\rm col}-1)e .
\]
Project onto the real column space of \(W\), by an orthogonal projection \(P\). The condition implies \(\|PM\|_F^2\ge(1-\eta)e\), since \((I-P)W=0\). The Hilbert–Schmidt Cauchy–Schwarz bound
\[
 \operatorname{tr}(P MM^t)\le
 \sqrt{\operatorname{rank}(W)\operatorname{tr}((MM^t)^2)}
\]
proves the claim. Positivity or a combinatorial partition of \(W\) is not assumed.

For a varying fiber with \(d\) digits, the unreduced digit-sum support has at most \((2b-1)^d\) raw words, so its integer sumset is no larger. Thus each fiber has size at most \(\sqrt3(2b-1)^{d/2}\). If the varying digits are a contiguous interval, after removing a fixed offset and a common power of \(b\) its sumset has size at most \(2b^d\), yielding \(\sqrt6\,b^{d/2}\). At the middle contiguous cut, a family of size \(b^{n/2-o(n)}\) therefore needs approximate real rank at least \(b^{n/4-o(n)}\) for any fixed \(\eta<1\).

## Arbitrary trivalent tree tensor networks

Put the \(n\) digit sites at the leaves of any tree with internal degree at most three. There is a cut using at most two edges whose leaf classes both have size between \(4n/9\) and \(5n/9\), up to bounded rounding. To see this, a weighted centroid gives at most three branches of at most \(n/2\) leaves. If the largest branch has at least \(4n/9\), cut it off. Otherwise call its size \(a\in[n/3,4n/9)\). A different branch has at least \((n-a)/2> 5n/9-a=:U\) leaves. In that rooted binary branch descend into a largest child until obtaining a subtree of at most \(U\) leaves, hence more than \(U/2\) leaves. Its weight together with \(a\) is between \(4n/9\) and \(5n/9\), since \(a+U/2\ge4n/9\). Take the union of the two detached pieces.

If each edge has bond dimension at most \(B\), flattening the output tensor across that cut yields a matrix of rank at most \(B^2\): sum over the at most two cut bond labels, grouping all disconnected pieces on their assigned side. Therefore an approximant of the specified quality to such a large \(\mathcal A\) must satisfy
\[
 B\ \ge\ \exp\!\left[\left(\frac{\log b}{4}
                   -\frac{5\log(2b-1)}{36}-o(1)\right)n\right].
\]
The exponent is positive for all \(b\ge2\), since \(b^9>(2b-1)^5\). For \(b=2\) this is \(512>243\); for \(b\ge3\), \(b^4>32\) suffices. Unlike a rectangle proof this applies despite signed tensors at every gate. It says nothing about networks with large cuts or general arithmetic circuits.

## Why the multiplicity threshold is real

At multiplicity four even the contiguous middle rank can equal one at square-root density. For block width \(m\), use Sidon sets \(U,V\subset[0,b^m/2)\) of sizes \(\gg b^{m/2}\). One elementary choice, for a suitable prime \(p\), is \(\{2p i+(i^2\bmod p):0\le i<p\}\): the two residue digits cannot carry to the \(i+j\) digit, and equality also gives equal sums of squares modulo \(p\), hence equality of the unordered pair in \(\mathbb F_p\). Bertrand's bound puts \(p\) on the required size scale. Let \(\mathcal A=\{u+b^m v:u\in U,v\in V\}\). The low block never carries across the boundary, so each sum has at most \(2\cdot2=4\) ordered representations. Nevertheless the middle membership matrix is one rectangle. Thus no bound uniform over all bounded multiplicities can force high rank at every prescribed balanced cut. This does not conflict with the separate low-treewidth or DNNF barriers, since this construction does not make the two within-block Sidon sets simple.
