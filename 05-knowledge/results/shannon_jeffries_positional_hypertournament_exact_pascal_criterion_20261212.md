# Which positional hypertournaments can fair dice realize?

A transfer from [the published proof of Jeffries's dice hypertournament conjecture](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md). The original score is the probability of winning a game of independent fair dice. Replace it in each nontrivial subset \(S\) of size at most \(r\) by an arbitrary rational rule \(w_S(k)\), where \(k=0,\ldots,|S|-1\) is the number of opponents beaten. Different subsets may use different scoring rules.

**The criterion.** A single family of fair dice with globally distinct labels can realize *every* assignment of weak score rankings to all these subsets if and only if
\[
c_S=\Delta^{|S|-1}w_S(0)\ne0 \qquad\text{for every nontrivial }S .
\]
In particular, each subset can name **any** finishing position, and the probabilities of finishing in that position can be ranked independently with exact ties. By contrast, expected Borda rank cannot prescribe independent rankings on triples once the pair scores are fixed. More strongly, in the nondegenerate case every rational simultaneous score table sufficiently close to the all-tied table is realizable exactly, subject only to the fixed sum of scores in each game. This does not prescribe a joint distribution of complete outcome orders.

## 1. An actual box of winner probabilities

Use the adjacent-switch construction in the linked proof. Its balanced baseline has exactly one unit face per player per layer; for every game \(S\) up to size \(r\) and every pair \(i,j\in S\), it reserves a collection of distinct layers on which a packet of adjacent swaps moves one winning outcome from \(j\) to \(i\) in \(S\), and has zero effect on every other game up to size \(r\). A Prouhet sign sum eliminates layer-index powers; a subset sign sum then isolates \(S\).

Reserve **both signs** of every pair packet simultaneously. In the published construction the offsets \(x\) of the designated layers are indexed by a bank of position pairs inside each arithmetic progression, plus a polynomial address for \(S\). Replace the number \(C\) of position-pair banks by \(2C\) and reserve one bank for each sign. In each bank choose the starting order of the adjacent pair to give its designated sign, using the same slot relabeling rule as in the source proof. The balance of a progression is independent of these slot assignments. The extraction at zero is unchanged: every layer in a packet is still \(l(1+Mx)\), with the same \(x\) across the signed \(l\)'s, and the two signs now have disjoint address banks. The complete corrected partition of remaining indices into balanced progressions applies unchanged with \(2C\). Thus \(F=O_r(n^r)\) unit layers suffice for this baseline.

Now replace each chosen adjacent swap by a fractional swap. Keep \(j\)'s face fixed and split the mass \(1/F\) of \(i\)'s face into two labels immediately below and above \(j\), in proportions \(1-t,t\), with the original side holding \(1-t\). All other comparisons at that layer stay fixed. Each layer belongs to only one packet. The mass of each player's earlier layers is unchanged, so the effect on each winning probability is exactly \(t\) times the full switch effect, and the changes for different layers add. Use a common \(t\) across the swaps of a packet. We can therefore choose the deviation of every \(p_i(S)=\Pr(i\text{ wins }S)\) independently in a small box in the space \(\sum_{i\in S}p_i(S)=1\): for example, transfer between a fixed root in each \(S\) and each of its other players, by amounts in \([-F^{-|S|},F^{-|S|}]\). Only one of the two signs needs to be active.

For rational targets the split masses are rational. A common denominator turns each into a bank of equally likely faces. Give each cloned face a distinct label in its own short block, retaining the original relative order of blocks. Since only one roll per player participates in a game, this retains every score and yields ordinary fair dice with distinct labels.

## 2. The exact triangular transport

Write \(B_j=1\) if \(i\) beats \(j\). For any \(U\subseteq S\setminus\{i\}\), the expectation of \(\prod_{j\in U}B_j\) is \(p_i(U\cup\{i\})\). Newton's identity now gives
\[
\mathbb E\,w_S\Big(\sum_{j\ne i} B_j\Big)
=\sum_{U\subseteq S\setminus\{i\}}
   \Delta^{|U|}w_S(0)\ p_i(U\cup\{i\}),
\]
taking the singleton probability to be one. This follows by applying \(w(k)=\sum_{\ell=0}^k \binom{k}{\ell}\Delta^\ell w(0)\) to the random count. No independence of the individual comparisons \(B_j\) is assumed.

The map from simultaneous winner deviations to simultaneous positional-score deviations is therefore triangular in subset inclusion. On the zero-sum score space belonging to \(S\), its diagonal block is multiplication by \(c_S\). Positional scores sum to a fixed number on each \(S\), because every roll assigns the distinct ranks exactly once. When every \(c_S\ne0\), the map is invertible on the direct sum of these zero-sum spaces: solve by increasing subset size. It carries a neighborhood of the tied winner table to a neighborhood of the tied score table, and rational data give rational inverse data. Choose arbitrarily small rational score differences with the prescribed weak ranks. This proves sufficiency.

If some \(c_S=0\), take such an \(S\) minimal by inclusion. Prescribe ties in all its proper nontrivial subsets. Induction with the same identity forces all their winner tables to be uniform, since their diagonal coefficients are nonzero. The score in \(S\) is now independent of \(p_i(S)\) and identical for every \(i\). A strict comparison prescribed in \(S\) is impossible regardless of how many faces are used. This proves necessity.

For a single finishing position \(k_0\), \(w_S(k)=\mathbf1_{k=k_0}\), so \(c_S=(-1)^{|S|-1-k_0}\binom{|S|-1}{k_0}\) is never zero. Thus for a triple with all pairwise win probabilities tied, the middle probability is \(1-2p_i(S)\): arbitrary middle rankings are obtained by reversing the desired winner rankings, while leaving all pair games unchanged. Linear Borda weights have \(c_S=0\) for \(|S|\ge3\).

The full single-player rank probability polynomial is likewise
\[
\mathbb E z^{\sum B_j}=\sum_{U\subseteq S\setminus\{i\}}(z-1)^{|U|}p_i(U\cup\{i\}).
\]
It exhibits the one new direction \((z-1)^{|S|-1}\) per player at each subset. Holding proper games fixed, any scoring rule tests exactly its pairing with this signed Pascal row. The 65,280 finite Newton checks used all subsets of 1 through 8 opponents for 128 integer score vectors at each size.
