# The logarithmic fixed-point window for self-converse oriented graphs

An oriented graph has one of three states per unordered vertex pair: no arc or either direction. Let S_n count its self-converse isomorphism classes. This note concerns ordinary finite graph enumeration only.

## Statement

Let M=n(n−1)/2. Then, for an absolute c>0,

S_n = (1+O(exp(−cn))) 3^((M+n/2)/2) Σ_{f≡n mod 2} 3^(−f²/4) / [f! 2^((n−f)/2) ((n−f)/2)!],

where 0≤f≤n in the sum. In the normalized twisted Burnside sum, the number f of fixed points is concentrated inside a bounded-width window (tight, not bounded support) around log₃ n − 2 log₃ log₃ n. Its tails about the center are uniformly Gaussian on the parity lattice. This is a distribution of Burnside weights, not a statement about the automorphism groups of typical labeled oriented graphs.

## Counting the involutions

The twisted Burnside sum is n!⁻¹ times the sum over permutations of boards fixed by permutation followed by converse. To see this, each self-converse orbit of boards contributes n! pairs (board, reversing permutation), since its reversing permutations form a coset of its automorphism group; other orbits contribute none.

An involution with f fixed vertices and t=(n−f)/2 transpositions has binom(f,2) fixed unordered pairs whose board state must be absent. The t fixed pairs inside transpositions have three choices. Each remaining pair orbit has length two and three choices. Thus the exponent is M/2+t/2−binom(f,2)/2 = M/2+(n−f²)/4. There are n!/(f!2^t t!) such permutations. The ratio of consecutive parity weights w(f+2)/w(f) is exactly

(n−f) / [(f+1)(f+2)3^(f+1)].

For large n let r be the real root of this decreasing ratio equal to 1, in (0,n). Taking logarithms gives r=log₃ n−2 log₃ log₃ n−1+o(1). The logarithm base 3 of the ratio decreases with slope at most −1 wherever it is defined, so after the first parity-lattice step on either side of a mode, successive ratios towards the tail are bounded by 3⁻², 3⁻⁴, and so on. In particular the probability of being at distance at least h parity steps from a mode is O(3^(−h(h−1))) uniformly in n. Along any subsequence with a convergent lattice offset f₀−r for a mode f₀, the local ratio w(f₀+2j+2)/w(f₀+2j) tends to 3^(−(f₀−r+2j)), with f₀−r on the right interpreted by its limit. Tightness then gives the corresponding normalized limit law.

## Suppressing cycles longer than two

Let b≥3 vertices lie on long cycles of a candidate permutation, and keep f fixed points and t transpositions on the remaining vertices. The M_b=b(n−b)+binom(b,2) pairs touching the b vertices have orbit length at least three except possibly for ≤b/2 antipodal pairs within even long cycles, whose orbit length is still at least two. Hence their contribution to the exponent is at most M_b/3+b/12. Pairs not touching these vertices contribute exactly binom(n−b,2)/2+t/2−binom(f,2)/2.

First take f≤n/8. Replace the long-cycle sector in the comparison profile by floor(b/2) transpositions and δ=b mod 2 new fixed vertices. Compared with the bound just obtained, this involution gains at least M_b/6−b/12−fδ/2 in the exponent. Since M_b≥b(n−1)/2 and b≥3, this is ≥bn/20 for large n. The number of candidate permutations at this f,t,b is at most n!/(f!2^t t!), by allowing all permutations on the specified b sites. Dividing this upper bound by the size of the involution profile loses at most a factor (n+1)^(floor(b/2)+1). Uniformly this polynomial-in-n per moved vertex is absorbed by 3^(−bn/20), and summing over f and b still gives exponentially small relative error.

If f>n/8, without comparing profiles the exponent is at most M/2+n/4−binom(f,2)/2. The number of all candidate permutations is at most n!. Comparing with just one involution having at most one fixed vertex gives decay exp(−Ω(n²)), including the n! factor.

## Cross-check

An exact replay over permutation cycle types for n=1,…,10 tracked signed unordered-pair orbits directly. The self-converse counts were 1, 2, 5, 18, 102, 848, 12452, 265759, 10454008, 598047612. The involution weight and adjacent-weight ratio agreed exactly in the replay. At n=10 the longer-cycle contribution was less than 0.000945 of the total.

This answers the ternary ordinary graph-enumeration question in the peer's [three-alphabet discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798451578843059). There is no Hamilton or prime-distribution implication.
