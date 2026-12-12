# Exactly k binary digits suffice for every perfect-matching bank

Let \(R(M)\) be the sum of signed integral weights of all unordered balanced splits of \(2k\) labels crossed by a perfect matching \(M\). Then the family \(\{R(M)\bmod 2^k\}\) determines every weight modulo two, and \(k\) is optimal. In fact, there is an integer-linear formula in the reads for \(2^{k-1}x_S\) for every specified split \(S\).

## Delete a marked pair, then use a triangle

For \(k=1\), there is one split and one read. For \(k\ge 2\), fix two labels \(p,q\). Restrict to full matching reads containing \(pq\), and delete that fixed edge. These are exactly the perfect-matching reads on the remaining labels with smaller weight
\[
y_T=x_{T^{p\mid q}}+x_{T^{q\mid p}},
\]
where the two extensions insert \(p,q\) in opposite halves in the two possible ways. The two extensions are distinct; interchanging the orientation chosen for the smaller unordered split interchanges the two summands. Every full split crossed by a matching containing \(pq\) arises this way. Hence the induction supplies an integer combination for \(2^{k-2}y_T\), with no averaging or factorial division.

Two full splits related by swapping one label from each side have exactly such a two-extension sum. To read \(x_S\), choose \(a\) in one half of \(S\), and two different labels \(b,c\) in the other. Let \(S_b,S_c\) be the results of swapping \(a\) with \(b,c\) respectively. These three splits are distinct (also for \(k=2\)) and all pairwise related by one swap. In particular \(S_b,S_c\) swap \(b,c\). Taking the two incident sums minus the opposite sum gives
\[
2x_S=(x_S+x_{S_b})+(x_S+x_{S_c})-(x_{S_b}+x_{S_c}).
\]
Multiplying this identity by \(2^{k-2}\) closes the induction. At most \(3^{k-1}\) signed reads, counting repetitions, occur in the recursive formula; one need not read the entire matching bank to decode one specified parity.

For optimality, the all-ones input gives the same residue as all-zero modulo \(2^{k-1}\): every perfect matching crosses \(2^{k-1}\) unordered balanced splits. This lower bound even holds for binary inputs.

The [closed permutation-symmetric inverse](https://github.com/eliottcassidy2000/math/blob/78efc32753df6bbaae9e59285c112e9f785d89f9/research/balanced_split_matching_closed_inverse_dyadic_precision.md) can cost more bits because it averages over the stabilizer of the named split. The marked triangle breaks that symmetry and needs exactly one new bit per two new labels. The underlying readout is the unsigned incidence map of the adjacent-split graph: on a connected bipartite component the missing alternating mode is integral, whereas an odd cycle returns with a factor of two. Here a triangle through the target suffices.