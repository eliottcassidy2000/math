# The prime-residue threshold for pinned Pollock repairs

Let F(u)=(u³−u)/6. For an odd prime P∈[N,2N] and a common W=W(N)→∞, take positive repairs D≤PW in sums of five F-values, with total index 5P, one index pinned at P, and all five indices distinct. The residue law is on D mod P. It can count either unordered representations with multiplicity or distinct D; below we specify when the latter is interchangeable. This is a restricted Pollock model, not a result on five-tetrahedral universality.

Define κ=2 log 3−4/3=0.863891… and fix any η>0.
- If W≤N^(2/3)(log N)^(κ−η), the law of representations has total variation 1−o(1) from uniform for every prime center. The same holds for distinct repairs for almost all prime centers.
- If W≥N^(2/3)(log N)^(κ+2+η) and W=o(N/√log N), both laws converge in total variation to uniform for almost all prime centers. Thus 2/3 is the sharp threshold in the power of N; a two-log-power gap remains.
- There is a quantitative raw sieve bound, with mean squared total variation ≪N(log N)^5/W^(3/2) on the common ball. It requires no prime-factor truncation. Separately, if W^(3/2)=o(N(log N)^δ(log log N)^(3/2)), where δ=Q(2/log 3)=0.270169… and Q(t)=t log t−t+1, then the entire residue support has size o(P), at every prime center.

## 1. The cubic clock is one product of three integer coordinates

For the remaining four indices write deviations d_i with sum zero; put x=d_1+d_2, y=d_1+d_3, z=d_1+d_4. Then x+y+z is even, the change is a bijection to that parity lattice, and
    D = P(x²+y²+z²)/2 + xyz/2.
This follows by expanding the four signed half-sums for d_i. In particular 2D≡xyz mod P. The exact repair window differs from the common parity ball x²+y²+z²≤2W in only O(W) lattice points when W≪N, by [the fixed-center sandwich](cauchy_pollock_maximal_center_quadratic_cap_and_pinned_asymptotic_20261210.md). The zero coordinates and any equality between the five deviations also cost O(W). We take one ordering of the four unequal deviations. The ball has M∼(π/36)(2W)^(3/2) such representatives. All exceptional deletions are o(M) and thus cost o(1) in total variation. Write R=√W and use a fixed enclosing box of side O(R).

## 2. Near-uniformity by sampling the integer product at Farey frequencies

Let a_m be the number of common-ball representatives with xyz=m≠0. All |m|≪R³. At distinct prime denominators P∈[N,2N] the fractions h/P, 1≤h<P, are all distinct, with circular separation ≥1/(4N²). The [Montgomery–Vaughan additive large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives
    Σ_P Σ_{h=1}^{P−1} |Σ_m a_m e(hm/P)|² ≪ (N²+R³)Σ_m a_m².
After division by M² and by the number of prime centers, Parseval and Cauchy–Schwarz bound mean squared TV by ≪(N log N)Σ a_m²/R^6. Multiplication by 2 is invertible at every center and leaves the distance to uniform unchanged.

For the raw bound Σ a_m²≪R³(log R)^4, first take absolute values and ignore the chamber. A pair of equal triple products has a 3×3 matrix of positive integers whose row products are the first triple and column products are the second: allocate each prime's row and column exponents by a greedy transport. Choose one allocation per pair; row and column products recover the pair. Dyadically index the nine entries by nonnegative integers k_ij, all row and column sums at most L=⌊log₂(O(R))⌋. For total deficit h=3L−Σk_ij, the row and column deficit triples admit O((h+1)^4) possibilities. Once margins are fixed, the upper 2×2 block determines the rest, at most (L+1)^4 choices. Each dyadic matrix contributes ≤2^(3L−h) actual integer matrices. Summing proves the stated raw bound.

For the sharper qualitative upper threshold, [Hardy–Ramanujan](https://ramanujan.sirinudi.org/Volumes/published/ram35.html) lets us delete o(M) triples so that Ω(|xyz|)≤(3+ε)log log R, with Ω counting prime factors with multiplicity. Indeed each coordinate has that normal order, and an o(R) exceptional coordinate set occupies o(R³) points in the entire box. Every remaining coefficient a_m is at most a fixed multiple of d_3(|m|)≤3^Ω(|m|), by assigning each prime occurrence to a factor. Thus the truncated squared coefficient sum is ≪R³(log R)^(3 log 3+ε log 3). The same large sieve, then Markov, gives uniformity in TV for almost all prime centers when W^(3/2)≥N(log N)^(1+3 log 3+1.5η), choosing ε small. The discarded mass is o(1) uniformly.

## 3. Below the threshold the obstruction carries nearly all the mass

For most triples in the common ball, ω(|xyz|)≥(3−ε)log log R, where ω counts distinct prime factors. Apply Hardy–Ramanujan coordinatewise and note that shared factors cost o(log log R) for most triples: the sum of pairwise overlap counts has bounded mean in the enclosing box, by Σ_l 1/l² over primes l. Boundary and equality deletions remain negligible. The number of positive integers m≪R³ meeting this lower bound for ω is
    ≪ R³(log R)^(2−(3−ε)log 3).
Indeed Σ_{m≤X}3^ω(m)≤Σ_{m≤X}d_3(m)≪X(log X)^2. The signed residues of these few integers carry 1−o(1) of the law at every prime center. If W≤N^(2/3)(log N)^(κ−η), their count is o(N), for small enough ε; this proves TV→1. This argument only asserts almost all *mass*, not absence of all other residues. For an unconditional support bound, the whole product image lies in the signed three-dimensional multiplication table and zero. [Koukoulopoulos's equal-sided table estimate](https://arxiv.org/abs/0809.1072) gives O(R³/((log R)^δ(log log R)^(3/2))) products and the separate support claim.

## 4. From unordered representations to distinct repairs

Use [Cauchy's within-shell estimate](cauchy_pollock_maximal_center_quadratic_cap_and_pinned_asymptotic_20261210.md) O(R^(7/3)(log R)^35)=o(R³), which continues to count within-shell collisions throughout the larger window: the translation argument does not rely on shell separation. Use [Parmenides's cross-shell calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796939021714859) for the additional collisions. In detail, a pair with different shells and equal repairs determines at most one center, and the shell shift is O(R³/N). For each shift there are O(R⁴) possible pairs by Cauchy–Schwarz and the three-square norm energy bound. The latter follows by writing A=x−y and B=x+y: A·B=0, and for A≠0, the primitive perpendicular lattice has determinant |A_prim| and O(R²/|A_prim|+R) points in the box. Summation over the primitive directions and their multiples gives O(R⁴); A=0 contributes O(R³).

Thus the total cross-shell pairs over all integer centers in [N,2N] is O(R⁷/N). Restricting to primes and dividing by their number loses at most a factor log N compared to the integer average; the mean relative collision loss is O(W² log N/N²)=o(1). For almost all primes, replacing the representation multiset by its distinct values changes TV by o(1). All claims concern modular distribution of these restricted repairs and do not guarantee every residue, let alone every integer height.
