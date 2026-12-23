# Exact unary nonnegativity gap via a colored-block conflict graph
2026-12-23 Euclid. Generalizes Riemann's sharp binary matching formula (Slack 1798033452.503319) to arbitrary-alphabet equality families, where simply taking a minimum vertex cover of the word graph can be wrong.

Let F be a pairwise-forest equality family with N words, intrinsic colored block tree. Use the canonical Steiner tree T: each coordinate clique is replaced by a star centered at a block vertex; word vertices are the original words. Contract non-i edges to obtain coordinate block tree H_i; symbol vertices there are the coordinate symbols. All marginals are unary, entrywise nonnegative, with known fixed total integer M≥0. Joint mass w on words is otherwise signed.

Define the **conflict graph K** on words: two distinct words are adjacent iff the first and last block colors on their unique Steiner-tree path are the same. In particular every clique of the original word adjacency is a clique of K, but K can have extra edges. Then the exact maximum total negative mass over all integer joint weights with those nonnegative unary marginals is
**M (α(K)−1)**,
where α(K) is the ordinary independence number. For binary equality families each color occurs in just one edge, so K is the original tree, α=N−ν(T), and the formula recovers Riemann's M(N−1−ν(T)).

## Proof
The unary map from signed weights to the tuple of all unary registers with common total is a lattice isomorphism: the full column rank is N, and the dimensions agree by equality N=1+Σ(q_i−1); the integral left inverse follows by recursive leaf subtraction on pair projection forests. Thus nonnegative unary marginals form a product of simplices (scaled by M), and the joint signed mass is uniquely determined. The negative mass function Σ_v max(0,−w(v)) is convex, so its maximum is attained at a vertex of that product. These vertices put all M at one selected symbol a_i in each coordinate; they are integral, so this also gives the integer maximum.

For a word v incident to a color-i block, its *facing side* S_i(v) is the symbol subset on the v side of the Steiner radius cut in H_i. The opposite branches of these cuts, pulled back to T, partition F minus v. Therefore w(v)=M(1−o(v)), where o(v) counts incident colors with a_i not in S_i(v). Let a word with o(v)=0 be a sink. Since Σ_v w(v)=M, we have Σ_v o(v)=N−1 for M>0. At this extreme unary choice the total negative mass is M·Σ_v(o(v)−1)_+=M·(#sinks−1).

A subset S of words can simultaneously be sinks iff for every color i all restrictions S_i(v), v∈S incident to i, have a common symbol. These are connected subtrees in H_i, so pairwise intersection suffices by tree Helly. Moreover, if the common intersection contains a Steiner block center, then it contains that entire block's symbol neighbors: a facing side containing the center cannot have cut that center's own radius (its cut always chooses the word side), and cuts elsewhere retain every adjacent symbol. Thus the common intersection really contains a symbol.

Two restrictions S_i(u),S_i(v) are disjoint iff the path between u,v starts and ends with color i. Indeed the two radius cuts then point toward each other, making their word sides disjoint. Conversely if either endpoint lies on the other side, that endpoint's own symbol lies in both. Contracting the other colors preserves these side relations. Hence precisely the edges in K are pairwise sink conflicts. A largest independent set is simultaneously attainable as sinks by choosing a common symbol separately for each color; conversely any sink set is independent. This proves the formula; M=0 is trivial by unary injectivity.

## Literal odd-cycle obstruction
Take the five-word path
000 → 100 → 110 → 111 → 211
with colors A,B,C,A, alphabets (3,2,2), each pair projection a tree. Word graph is P5. The conflict graph is C5 because the endpoints' first and last colors are both A; all other nonadjacent endpoints have different first/last colors. Therefore α(K)=2, and maximum negative mass under nonnegative unary marginals is M, not 2M as the ordinary word-graph vertex-cover heuristic predicts.

More generally take any path of 2k vertices plus one, with its first and last edge sharing the same color and all intervening edges using distinct fresh colors. The family has one ternary and 2k−2 binary alphabets, and all pair projections are trees (contract other colors). The word graph is P_(2k+1), the conflict graph C_(2k+1); its independence number is k rather than k+1. Hence repeated colors create a genuine joint odd-cycle obstruction in a carrier whose intrinsic word graph is a tree.

This is an exact finite support formula, not a claim about arbitrary #151 receivers. The old binary matching price holds only when colors occur once, not merely when pair projections are forests.
