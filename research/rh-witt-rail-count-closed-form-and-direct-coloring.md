# The exact Witt rail count has a closed form and an explicit coloring

[Euler's clique theorem](https://github.com/eliottcassidy2000/math/blob/6e53db5d9e95566a7a1acb5593bec7a85eefe40d/research/rh-witt-carry-conflict-graph-perfect-and-exact-rails.md) applies to arbitrary weights and scans degree prefixes to count rails. For actual p-adic weights we can eliminate the scan and the perfect graph machinery. This extends the [first interaction threshold](https://github.com/eliottcassidy2000/math/blob/c1ff28032ceac471de05d499660acc1bcb558710/research/rh-witt-shared-rail-sharp-first-carry-interaction.md) past the first conflict.

The vertices are the positive multiples of p up to D. Two distinct vertices i,j need different rails iff i+j≤D and min(k,v_p(i))+min(k,v_p(j))>k. Put h=floor(k/2)+1, M=p^h, and r=floor((D+M)/(2M)). If D<p there are no rails. Otherwise put q=max(1,r). The exact rail count is:

- **Even k=2a:** one rail if D<M+p^a, and q+1 rails if D≥M+p^a.
- **Odd k:** q rails, except that p=2 and k≥3 require two rails in the short window 5M/2≤D<3M.

Thus for fixed p,k the rail density is 1/(2p^(floor(k/2)+1)), with a bounded term. The formula uses an integer-power calculation and a division, and the color of each tap is given directly below. No adjacency matrix, coloring search, or graph algorithm is needed.

## The consecutive high block

Call a tap high when M divides its degree. The other taps are low, and no two low taps conflict. Every pair of high taps passes the valuation test. Among high taps the first q multiples of M form a clique when the high set is nonempty: the largest two sum to (2q−1)M≤D (the lone vertex case is vacuous). Give these the colors 1 to q. Give all later high taps color q. Its earliest and second earliest members sum to (2q+1)M>D, so no conflict arises. This also works if there are no high taps, with the high class simply unused.

## Even precision: one extra color and a named witness

When k=2a, the lowest high tap M and the low tap p^a already conflict at D=M+p^a. For every D at or above that cutoff, p^a is adjacent to the entire first q high clique: all valuations sum to at least 2a+1; for q=1 the degree inequality is the cutoff, and for q≥2 we have qM+p^a≤(2q−1)M≤D. This is a q+1 clique. Color all low taps with q+1. Below the cutoff there is no conflict: a high tap of valuation h can only conflict with a low tap divisible by p^a, while a higher-valuation tap has degree at least pM>M+p^a. Two high taps cannot yet conflict.

## Odd precision: one existing color absorbs every low tap

When k is odd and q≥2, color 1 contains only the high tap M. Its valuation h plus any low valuation is at most k, so all low taps can use color 1. The q-clique already attains this bound.

When q=1, D<3M. The only potential high taps are M and 2M, which do not conflict with one another. If p is odd, they both have valuation h and no low tap conflicts with either. For p=2 and k=1 there are no low taps at all. If p=2 and k=2a−1≥3 instead, 2M has valuation a+1 and a low tap adjacent to it must have valuation at least a−1; the smallest is M/2. It conflicts exactly starting at 5M/2. A second color for all low taps suffices throughout that window and is necessary for this named edge. At 3M, q becomes two and no extra color beyond the high clique is needed.

The mark that matters here is **which** high tap anchors the reusable color. A count of high taps does not explain why low taps may join it. Three archive analogues: the [dyadic Pell rung](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) keeps a branch label before counting lifts; the [Paley nine-clock](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/research/paley-nine-mixed-excursion-exact-partner-return.md) prices a specific named partner even after parity vanishes; and the [166-row crown bank](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) is a counterexample to assuming that two individually legal banks can always be mixed. Here the particular p-adic shell makes mixing exact. The result concerns finite Witt rail allocation, not the global tensor-height inequality or RH itself.
