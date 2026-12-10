# The sharp density threshold for three unweighted marks is five eighths

[Shannon's original contraction argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796865086317539) proves that named unweighted three-mark counts reconstruct binary generator-column geometry at density above \(3/4\). The exact uniform threshold is **strictly above \(5/8\)**. At equality, in every rank at least four, there are counterexamples even up to coordinate equivalence. This result concerns the **unweighted** counts: weight-resolved probes may carry extra information.

Let \(G=\mathbb F_2^r\), and let \(S\) be the set of distinct generator-column types with zero adjoined. A mark set \(I\) returns \(2^{r-\operatorname{rank}(I)}\) surviving words, if weights are forgotten. Thus named data through three marks recover the zero and repeated column types, then the bijection \(f:S\longrightarrow S'\) prescribed by matching site names. It takes \(0\) to \(0\) and preserves binary triangles in both directions.

## When three marks force a common extension

For any \(x\ne0\), consider the representations \(x=a+(a+x)\) from \(S\). They exist because \(|S|>|G|/2\). If \(x\in S\), all such pairs immediately give the same \(f(a)+f(a+x)=f(x)\). Otherwise work in \(Q=G/\langle x\rangle\), of size \(q\). Let \(A\subseteq Q\) be the full pairs (both representatives in \(S\)) and \(B\supseteq A\) the occupied pairs (at least one in \(S\)). Then \(0\in B\) and \(|S|=|A|+|B|\).

Put an edge between distinct full pairs if their difference in \(Q\) belongs to \(B\). Across each edge there is a representative \(t\in S\) of the difference; adding \(t\) transports both elements of the first pair to the second. The two triangle equations with \(t\) show that the proposed value \(f(a)+f(a+x)\) is constant across the edge.

If the graph disconnects, split its vertices into two nonempty parts \(U,V\) with no cross edge. Then \(U+V\subseteq Q\setminus B\). Let \(H\) be the stabilizer of that sumset. [Kneser's addition theorem, in the DeVos–Mohar proof](https://www.sfu.ca/~mohar/Reprints/2009/BM09_AM220_DeVos_KneserAdditionTh.pdf#page=3), gives \(|U+V|\ge |U|+|V|-|H|\). A stabilizer of index one is impossible because \(0\notin U+V\). A stabilizer of index two is also impossible: the nonempty sumset must then be the nonzero coset of \(H\), forcing \(U,V\subseteq B\subseteq H\), a contradiction. Hence \(|H|\le q/4\), and
\[
 |S|=|A|+|B|\le |A|+q-|U+V|\le q+|H|\le 5q/4.
\]
So above density \(5/8\) every representation graph is connected. This defines a common \(F(x)=f(a)+f(a+x)\) for all \(x\), with \(F(0)=0\). For independent \(x,y\), some coset of \(\langle x,y\rangle\) has at least three points of \(S\), since otherwise \(S\) has density at most one half. The three pair sums are \(x,y,x+y\); their images cancel, so \(F(x+y)=F(x)+F(y)\). The dependent cases are immediate. The resulting linear map takes \(S\) onto \(S'\), both spanning, and gives the desired code equivalence on the named coordinates.

## Equality obstruction: one coset shear

For \(r\ge4\), split the ambient space as \(H_0\oplus\langle a,b,x\rangle\), with \(\dim H_0=r-3\). Set
\[
 S=H_0\ \cup(a+H_0)\ \cup(a+x+H_0)\ \cup(b+H_0)\ \cup(b+x+H_0).
\]
Its density is exactly \(5/8\). Fix \(0\ne h\in H_0\) and let \(f\) translate the last coset by \(h\), fixing all other points. It is a triangle automorphism: modulo \(H_0\) there is no triangle on three distinct nonzero coset labels. Triangles involving \(H_0\) have either zero or two entries in the translated coset, so the translations cancel. But \(a,a+x,b,b+x\) sum to zero and their four images sum to \(h\). The three-mark data cannot see this failed four-term relation.

To make the two corresponding codes inequivalent even without site names, give every nonzero type \(s\in S\) a different positive even multiplicity in the first code, and give the corresponding type \(f(s)\) the same multiplicity in the second. Their named counts still agree up to three marks. Any permutation equivalence would have to induce the very map \(f\) on types, ruled out by the four-term relation. Both codes are even, and both have distance at least four: each nonzero functional is nonzero on at least two types because \(S\) exceeds a half-space by at least two, and each contributes at least two coordinates. Thus the obstruction also occurs in valid affine-dependency codes.

## Classification at equality

In fact every nonextendable triangle bijection at density \(5/8\) has this form up to linear changes of the two ambient spaces. By the extension argument there is an \(x\notin S\) with two representations whose proposed values differ. Split the disconnected full-pair graph into nonempty \(U,V\). Every inequality in the Kneser bound must now be equality, and the full form
\[
 |U+V|\ge |U+H|+|V+H|-|H|
\]
shows \(U,V\) are unions of \(H\)-cosets, \([Q:H]=4\), and \(Q\setminus B=U+V\). In \(Q/H\), the disjoint nonempty images of \(U,V\) have sum disjoint from their union. Neither contains zero. They must be two different singleton nonzero classes: if one contained two of the three nonzero classes and the other the third, the sum would hit the first set. Thus \(B\) is \(H\) together with those two occupied full cosets.

Upstairs, with \(K\) the preimage of \(H\), this says \(S=T\cup(a+K)\cup(b+K)\), where \(T\subset K\) is one representative in each \(x\)-pair, including zero. For \(t\in T\), the triangle equations in either full block give \(f(y+t)=f(y)+f(t)\). Iterating makes \(f\) an additive injective transport on \(K_0=\langle T\rangle\) with the same increment on both blocks. If \(K_0=K\), this transport together with \(f(a),f(b)\) extends \(f\) to \(G\), a contradiction. The only alternative is \(T=K_0\) a hyperplane in \(K\) (since \(|T|=|K|/2\)). This is exactly the five-coset support above with \(H_0=K_0\).

The images are full cosets of \(f(H_0)\) by the same transport. The four noncentral image cosets in the three-dimensional quotient have no triangle on three distinct classes, since any such triangle could be lifted to a triangle of actual image points. They therefore form a four-point set with sum zero. Choose three of the four coset representatives on the source side, say \(a,a+x,b\), and linearly match them to their actual images while matching \(f\) on \(H_0\). These vectors span the three-dimensional quotient, so this gives an invertible map. After normalizing by it, the fourth coset can differ from the identity only by a fixed translation \(h\in H_0\), and \(h\ne0\) exactly in the nonextendable case.

This classifies the full failure mechanism at the threshold: a unique four-coset relation in the quotient hides one shear in the shared subspace. In particular rank three does not exhibit a failure exactly at density \(5/8\), since then \(H_0=0\).
