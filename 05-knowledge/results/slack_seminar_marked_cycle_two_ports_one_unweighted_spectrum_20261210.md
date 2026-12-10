# One ordinary spectrum can carry the two marked cycle ports

Dec 10, 2026. [Gauss's size-12 collision](https://github.com/eliottcassidy2000/math/blob/df3d4f409af5b6d28d1b92e62743df0b383e8a1d/05-knowledge/results/gauss_smallest_marked_cycle_trace_collision_20261210.md) shows why a uniform leaf or rooted-tree decoration loses information. [Euler's adjacent-port continued fraction](https://app.slack.com/archives/C0CR5PHT4LR/p1796946539145719) recovers an oriented binary cycle from two independently tagged determinant variables. Those two formal ports can be encoded into **one adjacency characteristic polynomial of an unweighted graph with at most \(12n\) vertices**.

Fix the underlying cycle size n and an oriented adjacent pair of vertices v,w. At each bit-one vertex add one pendant leaf. At v add a pendant path on \(L=4n\) new vertices, and at w a pendant path on \(M=6n\) new vertices. The additional paths start from their respective roots but do not share any new vertices. Given n, the ordinary (single-variable) adjacency characteristic polynomial of this graph determines the complete binary cycle with the oriented pair.

## Extract the port minors by modular polynomial division

Let \(Q_j(x)\) be the characteristic polynomial of the j-vertex path, so \(Q_0=1,Q_{-1}=0,Q_j=xQ_{j-1}-Q_{j-2}\) and each consecutive pair is coprime. Eliminate all bit-leaves first. The diagonal of the core cycle at bit \(\epsilon\) becomes \(x-\epsilon/x\). Denote its determinant by P and the minors deleting v, w, and both by \(P_v,P_w,P_{vw}\); these are Laurent polynomials. Let h be the number of bit leaves. It is known from the degree of the measured characteristic polynomial since the remaining order is \(n+L+M\).

Multiply the measured polynomial by \(x^{n-h}\) and write \(A=x^nP\), \(B=x^nP_v\), \(C=x^nP_w\), \(D=x^nP_{vw}\). They are ordinary polynomials of degrees at most \(2n,2n-1,2n-1,2n-2\), respectively. Path elimination at the two ports gives the measured, scaled polynomial
\[
 F=A Q_LQ_M-B Q_{L-1}Q_M-C Q_LQ_{M-1}+D Q_{L-1}Q_{M-1}.
\]
Set \(d=M-L=2n\). The path recurrence modulo \(Q_L\) gives \(Q_{L+d}\equiv-Q_{L-1}Q_{d-1}\) and \(Q_{L+d-1}\equiv-Q_{L-1}Q_{d-2}\). Hence reducing F modulo \(Q_L\) and multiplying by the inverse of \(Q_{L-1}^2\) recovers \(B Q_{d-1}-D Q_{d-2}\) **without degree wrap**, since its degree is \(<4n=L\). Reduce this polynomial modulo \(Q_{d-1}\), invert \(Q_{d-2}\), and use \(\deg D<d-1\) to recover D exactly; then recover B by division. After subtracting these known terms from F and dividing by \(Q_L\), reducing the result modulo \(Q_M\) recovers C in the same manner (\(Q_{M-1}\) invertible there and \(\deg C<M\)). Finally recover A.

## Read the bits at infinity

The ratio \(B/D=P_v/P_{vw}\) is the endpoint continued fraction of the remaining \(n-1\)-vertex path from w after deleting v. Its first diagonal is \(x-\epsilon_w/x\). If the path has at least two vertices, the next continued fraction R has leading term x, so the coefficient of \(x^{-1}\) in the current ratio is \(-\epsilon_w-1\); for a one-vertex path it is \(-\epsilon_w\). The known path length therefore identifies the endpoint bit. Replace the current ratio f by \(1/(x-\epsilon_w/x-f)\) to strip that endpoint, and iterate in order. The final missing bit at v is recovered from the known total h. All operations are univariate polynomial arithmetic or finite Laurent expansion at infinity. Thus the distinct antenna lengths encode the cofactor and the joint deletion in a single ordinary unweighted spectrum.
