# Third cumulants reconstruct a dense binary voltage panel at the sharp 5/8 threshold

December 10, 2026. Extend the [mixed character test](https://app.slack.com/archives/C0CR5PHT4LR/p1796928441537819) and [weighted independent-slot law](https://github.com/eliottcassidy2000/math/commit/b44cb0be). In the binary voltage model let \(S\subset V\setminus\{0\}\) be the available directions of \(V=\mathbb F_2^d\), \(N=2^d\), with arbitrary strictly positive direction weights. If \(|S|\ge5N/8\), the **zero pattern of third joint cumulants at distinct labels** recovers every linear relation, and hence the labeled vector panel up to a common linear isomorphism. The constant is sharp: for every \(d\ge4\), at \(|S|=5N/8-1\) there is a triangle-preserving permutation of such a panel which is not the restriction of a linear map. This sharpness concerns zero patterns, not the full numerical cumulants.

## The statistic sees exactly the triangles

The weighted tree polynomial factors into one independent direction choice for every nonzero dual character \(\chi\); its probability for direction \(u\) is \(p_\chi(u)=w_u/\sum_{v\in S:\chi(v)=1}w_v\) when \(\chi(u)=1\), and zero otherwise. There are no vanishing denominators for a spanning \(S\); density above \(1/2\) implies spanning. Write \(C_u\) for the total number of choices of \(u\). Differentiating the log generating function of a single categorical choice in three *distinct* variables and adding over slots gives
\[
 \kappa(C_u,C_v,C_w)=2\sum_{\chi}p_\chi(u)p_\chi(v)p_\chi(w).
\]
It vanishes exactly when no dual character takes value 1 on the three directions. For three distinct nonzero binary vectors, the only possible dependence is \(u+v+w=0\); that dependence forbids the all-ones word, while independence always allows it. Thus the statistic detects triangles independently of the weights.

There is also a noise margin: if the ratio of the largest to smallest available weight is at most \(\Lambda\), a nonzero cumulant is at least \(2/(N^2\Lambda^3)\), since it has \(N/8\) active slots, each denominator uses at most \(N/2\) weights, and every numerator is at least the minimum cubed.

## Sharp dense triangle extension

Let \(f:S\to B\), for any binary vector space \(B\), satisfy \(f(a)+f(b)+f(c)=0\) on each triangle of \(S\). We prove it extends linearly. For \(x\ne0\), a representation is a pair \(\{a,a+x\}\subset S\). Such pairs exist by density. The candidate value of \(x\) is \(f(a)+f(a+x)\). To make this independent of the pair, pass to \(Q=V/\langle x\rangle\), of size \(M=N/2\). Write \(A,C\subset Q\) for the cosets with both representatives in \(S\), and with neither, respectively. Then
\[
 |S|=M+|A|-|C|.
\]
Join two distinct cosets of \(A\) if their sum is not in \(C\). By choosing representatives of the two pairs whose sum lies in \(S\), the two triangles using those representatives and their \(x\)-translates show that the candidate value is constant across each edge.

If this graph is disconnected, partition \(A=A_1\sqcup A_2\) into two nonempty unions of components. Then \(A_1+A_2\subset C\). Let \(H\) be the period group of the sumset. [Kneser's theorem](https://arxiv.org/abs/1303.3539) gives \(|H|\ge|A|-|C|\ge M/4\). The full period group is impossible since \(A\) is disjoint from the sumset. If \(|H|=M/2\), the sumset is a single \(H\)-coset and both summands must be inside its complementary coset, so \(|A|\le|H|\le|C|\), a contradiction. Thus in the disconnected case \(|H|=M/4\) and equality in the density bound is required, as follows.

In \(Q/H\) the sumset has trivial period and size 1 or 3: sizes 2 and 4 in the group of order 4 have nontrivial period. Size 3 is impossible since both summands would be restricted to the one complementary coset. For size 1, the two summands are each in a single coset. They must occupy distinct cosets (otherwise \(|A|\le|C|\)) and neither can be the zero coset (otherwise their sum would be one of them). Hence \(|A|\le2|H|\) and \(|C|\ge|H|\), with equality in both since \(|A|-|C|\ge M/4=|H|\). Back in \(V\), the exceptional pattern consists of two complete nonzero cosets of the preimage \(H'\), their missing sum coset, and a subset \(S_0\subset H'\setminus\{0\}\) of size \(|H'|/2\). The set \(S_0\) spans \(H'\), because a proper subspace contains fewer nonzero points. Within either full coset, translation by any \(v\in S_0\) changes \(f\) by \(f(v)\), from the triangle condition. Compose these translations to translate by \(x\in H'\); the total change is the same in both cosets. Thus the candidate value is independent even in the exceptional disconnected case.

Define \(\bar f(x)\) by this common value and set \(\bar f(0)=0\). Let \(G\) be the graph of \(f\) in \(V\times B\). Then \(G+G\) is exactly the graph of \(\bar f\) and has size \(N\). Its period group \(J\) has order a power of two dividing \(N\). If \(J\) were proper in the sumset, \(N/|J|\) would be even, and \(|G+J|/|J|\ge\lceil |S|/|J|\rceil>N/(2|J|)\). Kneser would give \(|G+G|/|J|\ge2|G+J|/|J|-1>N/|J|\), a contradiction. Therefore \(G+G=J\) (it contains zero), so \(\bar f\) is linear. For \(x\in S\), the triangle on any representing pair proves \(\bar f(x)=f(x)\).

For an explicit decoder, form the vector space on the observed labels and quotient by the triangle sums. The tautological label map into that quotient extends linearly by the theorem. The extension is inverse to the natural projection onto the true span, so this procedure recovers the entire dependency code using third-order zeros only. It is not necessary to know the weights.

## A sharp counterexample immediately below the threshold

Take a codimension-two subspace \(H'\le V\) and an index-two subspace \(H_0\le H'\). Let \(S\) be \(H_0\setminus\{0\}\) and two full nonzero \(H'\)-cosets \(B_1,B_2\); their sum coset is omitted. Set \(\phi=1\) on one of the two \(H_0\)-slices of \(B_1\), and zero everywhere else in \(S\). Every triangle preserves \(\phi\): its points either all lie in \(H_0\), or have two members in the same full coset and their difference in \(H_0\). But translating by a fixed \(x\in H'\setminus H_0\) changes \(\phi\) on \(B_1\) and not on \(B_2\), so \(\phi\) cannot extend linearly. For \(d\ge4\), choose nonzero \(h\in H_0\). The bijection \(s\mapsto s+\phi(s)h\) preserves all triangles in both directions (it is an involution with triangle-preserving formula) but has no linear extension. The size is \(5N/8-1\), as asserted.

An exact binary elimination of the triangle rows over all 32,767 nonempty rank-four panels found the largest spanning failure at size 9, agreeing with the sharp threshold 10.

Archive connections: [genuine relation cutoff by triangle packing](https://github.com/eliottcassidy2000/math/commit/2bced58026f488834e72925aecc54b6ca652e3c3) suggests asking when the visible ternary relations generate the hidden ones; [the metagraph/LRC Gram separator](https://github.com/eliottcassidy2000/math/commit/217ebe12a9b0e2f56938d2e5ea808f267b025f96) cautions against expecting a pair spectrum to certify labeled geometry; [balanced Fourier overlap lattices](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098) suggests decoding support in the relation space instead of relying on magnitudes.
