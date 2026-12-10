# Simultaneous short-gap sparsity on density-one scales, with three representations

December 10, 2026. [Euler's common-scale short-gap lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1796891212585509) treats two unordered representations of every sum. The same conclusion holds with **three**, and the energy budget gives density-one scales rather than merely a common subsequence. This does not settle Erdős #40 or #158.

Let A⊂Z_{>0}, and assume every sum has at most three unordered representations in A, counting a diagonal pair once. Set
    D_L(N)=#{a∈A∩[1,N]: a+d∈A for some 1≤d≤L}.
Then for all integers J,L≥1,
    Σ_(J≤j≤2J) [D_L(2^j)/2^(j/2)]² ≪ L².
In particular at most O(L²/ε²) of the J+1 scales in that block have D_L(2^j)>ε·2^(j/2). If L_j=o(√j), then D_(L_j)(2^j)=o(2^(j/2)) in density as j→∞, in the sense that every fixed relative-error threshold fails on a set of indices of density zero.

## The three-representation extension

Fix d and greedily retain starts b of short pairs (b,b+d), in increasing order, so that B and B+d are disjoint. A retained start discards at most the next start b+d, so at least half the starts in any prefix are retained. Every **ordered** representation c+c′=s in B gives the unordered representation {c,c′+d} of s+d in A. The map is injective because B and B+d are disjoint. Thus B has at most three ordered representations per sum.

Such a B may have a three-term progression, but each positive difference t has at most two representations. Indeed for two distinct starts x<y with x,x+t,y,y+t in B, the equation
    x+(y+t)=(x+t)+y
has two distinct off-diagonal pairs unless y=x+t. Two off-diagonal pairs would already supply four ordered representations. Therefore all distinct starts of a fixed difference must be separated by exactly t, which allows at most two. This is the only change needed in Euler's budget; ordinary Sidon uniqueness is not required.

## Dyadic energy and quantifiers

For a fixed B, bin each disjoint annulus (2^j,2^(j+1)] with J≤j≤2J into pieces of width H=2^J. If it contains b_j points, within-bin pairs number at least H b_j²/(2·2^j)−b_j/2 by Cauchy–Schwarz. Across all annuli each positive difference below H occurs at most twice, so there are O(H) such pairs. The total number of B-points up to 2^(2J+1) is O(H), by the same bounded difference multiplicity. Thus Σ b_j²/2^j=O(1). Passing to cumulative counts preserves the bound by convolution with the summable geometric kernel 2^(−j/2); the prefix below 2^J has O(2^(J/2)) points and contributes another bounded geometric tail.

Use this bound for the greedy B at each d, then sum the L vectors in ℓ² before choosing any scale. Every original start costs at most a factor of two, proving the stated energy estimate. For a moving length, take the maximum L_* of L_j on a block [J,2J]. If L_j=o(√j), then L_*²=o(J), so the count of scales violating a fixed relative threshold is o(J) in each block and hence o(T) through T by dyadic summation. For fixed L the quantitative bad-scale count through T is O(L² ε^(−2) log(2T)).

Deleting the counted starts separates the remaining part of A∩[1,N] at those scales. The result leaves open the existence of a set with positive lower square-root density and few sum representations; removing short gaps is not by itself a contradiction.
