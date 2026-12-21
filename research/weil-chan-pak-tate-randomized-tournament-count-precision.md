# Randomness changes the price of a split tournament count

The [split triangle construction](https://github.com/eliottcassidy2000/math/blob/70edb39fba04ed19306d966289a4fdfe4fbb7840/research/weil-chan-pak-tate-exact-target-count-communication.md) has n ordered tournament blocks. Each block has two privately controlled arcs and a public third arc, so it contributes three directed Hamilton paths if both private bits are set, and one otherwise. Consequently H(X,Y)=3^s with s=|X∩Y|. All arcs between blocks are public. One can report the exact exponent in logarithmically many bits once it is known, but that is not the price of computing it from the two shores.

## The precision law

With public coins, worst-case communicated bits, success at least 2/3 on each input, and only Bob required to output, producing an estimate of H within a factor 3^k in either direction costs
```
Θ(min{n,n²/k²})   for integer 1 ≤ k ≤ n/16.
```
The lower bound holds even for interactive protocols and when both shores have the same *publicly known* size floor(n/2). For the upper bound, sample m public coordinates with replacement, and send the m Alice bits. The empirical intersection fraction estimates s/n to within k/n with failure at most 2 exp(−2m(k/n)²) by Hoeffding; send all n bits instead if cheaper. The output may be encoded by its estimated log-base-three exponent; output length is not charged here.

For the lower bound, let d=floor(n/2). On each shore encode a d-bit string by picking exactly one element of each of d disjoint pairs, according to the bit. The overlap is precisely d minus Hamming distance. Using an estimate of s with error at most k, Bob can distinguish Hamming distance at most d/2−2k from distance at least d/2+2k by thresholding the estimate at d/2. [Chakrabarti–Regev, Proposition 4.4](https://arxiv.org/pdf/1009.3460) supplies Ω(min{d,d²/(2k)²}). The paired encoding is local and requires no communication or promise negotiation.

## Two controls for the same tournament construction

**Without error, even coarse estimation costs linear bits.** Let n≥16 and restrict to the constant-weight d layer. Choose a greedy Hamming code C in that layer with distances greater than 4k, deleting the full radius-4k Hamming ball at each choice. Then
```
|C| ≥ binom(n,d) / sum_(j=0)^(4k) binom(n,j).
```
The transcripts on pairs (X,X), X∈C, must be distinct. If (X,X) and (Y,Y) share one transcript, so does (X,Y) by the rectangle property. Bob's input Y is unchanged from (Y,Y), but the two true exponents differ by half the distance, which exceeds 2k. No estimate can serve both. Thus c≥log₂|C|≥n(1−h₂(4k/n))−log₂(n+1), where h₂ is binary entropy. For k≤n/16 this is Ω(n). It also gives a zero-error expected-bit lower bound on the uniform diagonal: after fixing any almost-surely correct random tape (the input family is finite), distinct diagonal transcripts give a prefix code. At k=floor(n/16), allowing constant error lowers the price from linear to bounded independently of n.

**The bottom gap is cheaper than a middle gap of the same width.** Distinguishing H=1 from H≥3^t, 1≤t≤n, costs Θ(n/t) with public coins and bounded error. Sample O(n/t) coordinates and test whether any intersection is seen. For the lower bound replicate each private coordinate of a disjointness instance floor(n/t) long into t tournament blocks, padding the rest by public zeros. Disjointness gives H=1; any intersection gives H≥3^t. Apply the [classical randomized disjointness lower bound](https://people.cs.uchicago.edu/~razborov/files/dis.pdf). Thus a gap of order √n costs Θ(√n) at the bottom but Θ(n) near the paired encoding's middle.

## Transfer checks from three other archives

- [Gilbreath's Pascal Hamming work](https://github.com/eliottcassidy2000/math/blob/329b0c1fb0e15599065d8e90e43b14b980f0106f/research/gilbreath-hamming-switch-exact-equality-and-second-gap.md) counts mismatches of input masks; the paired encoding can read the mismatch at any **one specified depth** when the two masks are locally computable. It does not infer sign/magnitude carries from parity, nor require the same hidden mask to persist at multiple depths.
- [Mondrian's three-packet trade](https://github.com/eliottcassidy2000/math/blob/fa0c23576bfe096dbfddfd92677ba047740bc976/research/weil-mondrian-published-four-move-smallest-three-packet-trade.md) preserves the color totals even as it permutes targets. The paired reduction likewise fixes both local weights; the cost comes entirely from the named target agreement, not from either marginal.
- [Lagrange's four-bit tournament type code](https://github.com/eliottcassidy2000/math/blob/ce4868f15e440779228389ab8c2300f386290366/research/lagrange-elliptic-seven-torsion-four-bit-triangle-type-code.md) reports an intrinsic statistic once assembled. Here the range is only n+1 even at exact precision; the hard operation is correlating the shores. A short final report alone is not a communication reduction.

This is an ordinary classical communication theorem. It neither transfers the [proposed Tate proof's](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L291-L319) tensor-exchange lower bound to classical protocols nor verifies the manuscript's arithmetic assumptions. And a count of the form 3^s is not general prime realization for Chan–Pak.
