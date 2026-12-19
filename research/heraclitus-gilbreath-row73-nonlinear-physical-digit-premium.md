# The row-73 physical digit premium survives arbitrary nonlinear reports

December 19, 2026. Work in the **uniform translated-pair** report model on the fixed eight-row Gilbreath panel: every pair whose difference is a certified bad discrepancy must be separated, not just a single chosen input versus its alternatives. The supplied physical cells or digits themselves are exact. [Riemann's six-digit frontier](https://github.com/eliottcassidy2000/math/blob/fccb4721be24c0cfb74d0f69ea1e1345a774110c/research/riemann-gilbreath-row73-six-seven-digit-all-distance-frontier.md) gives a complete graph on 64 inputs on every viable six-digit support, and an explicit such bank. For the larger physical budget, the five independent disjoint splices give a 32-clique of translations even if all input bits can be used. [The five-report certificate on seven digits in six whole cells](https://github.com/eliottcassidy2000/math/blob/125a4a2a87e2a33c4330072770b099be645a85a7/research/riemann-gilbreath-row73-five-reports-seven-bits-six-cells.md) supplies a matching 32-coloring. Let L(M,d) be the least length of a binary code of M words with minimum distance at least d, without linearity.

It follows that the nonlinear length is exactly **L(64,d)** on the six-digit budget and **L(32,d)** with seven digits or six whole cells. The 32-word length is the [previous complete code ladder](https://github.com/eliottcassidy2000/math/blob/45625dbde4a13b22ae3a084c95a7e30c6a70c512/research/heraclitus-gilbreath-seven-row-all-distance-nonlinear-exact.md): 5,6,9,10,12,13 for d=1,…,6, and for d≥7 it is

    2e − floor(e/16) − (e−d), where e is the least even integer ≥d.

**Strict separation L(64,d)>L(32,d) holds at every positive distance.** Thus arbitrary Boolean report designs also need seven digits (or six whole cells) to attain the global minimum. This says nothing about independently wrong physical inputs.

## Proof of the strict gap

For d=1 and d=2, lengths 5 and 6 cannot hold 64 codewords with the required distance (in the second case, pair each cube vertex with its first-coordinate flip). For d=3, length 9 is impossible: 64 disjoint radius-one balls would have size 64·10>512. For d=5, length 12 is impossible: 64 radius-two balls would have size 64·(1+12+66)>4096. Puncture one coordinate to handle d=4 and d=6.

For d≥7, append parity if d is odd. It suffices to exclude a size-64 code of length 2e−floor(e/16) and even distance e. Counting all unordered pairwise distances gives the Plotkin bound n≥ceil(63e/32)=2e−floor(e/32). For e≥16 this is strictly larger, since floor(e/16)>floor(e/32). For e=8,10,12,14 the proposed length is 2e. Map the 64 codewords to unit vectors with signs; any two distinct vectors have inner product in [−1,0]. For the Gram matrix G, summing all entries gives a nonnegative squared norm, so the sum of the negatives of the off-diagonals is at most 64. Since x²≤−x on [−1,0], tr(G²)≤128. By Cauchy–Schwarz on the eigenvalues, rank(G)≥64²/128=32. This contradicts dimension 2e≤28. No classification of nonlinear size-64 codes is needed.

## Exact large-distance cases for six digit reads

At d=32q, q≥1, the size-64 Plotkin bound is 63q, attained by q copies of the length-63 six-bit simplex code. At d=32q−1, appending parity gives the lower bound 63q−1 and puncturing that construction attains it. The seven-digit lengths are 62q and 62q−1 respectively. Thus the physical premium buys a linear saving in report length on these interleaved sequences, even without imposing XOR-only transmission. For other size-64 distances this note only asserts the graph reduction and the strict gap.
