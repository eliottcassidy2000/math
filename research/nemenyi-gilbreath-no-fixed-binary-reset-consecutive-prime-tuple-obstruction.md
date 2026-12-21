# Every fixed Gilbreath reset depth fails somewhere on actual consecutive primes

The [million-gap certificate](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) used a genuine finite binary reset at row 146 and asked for a prime-side explanation of why the named parity collars have enough ones. No fixed reset depth or fixed parity horizon can renew uniformly across all actual prime endpoints. This is a consequence of a consecutive-prime tuple theorem, not a sporadic numerical exception and not a counterexample to Gilbreath's first column.

**Claim.** Given K≥1, q≥2 and H≥1, there is a fixed bounded-span shape repeated arbitrarily far out on actual consecutive primes, whose K consecutive half-gaps have an entire nonempty absolute-difference triangle divisible by q, and **every entry is greater than H**. In particular:
1. For each fixed interior row r, its values over the entire consecutive-prime tape are unbounded; it is not globally binary or globally bounded by a fixed cap.
2. For each fixed K, infinitely many marked endpoints have their first K diagonal driver parities all zero. In fact the same holds modulo any preassigned q, with an actual bounded local cap depending on K,q,H.
3. The finite renewal certificate is not contradicted: these witnesses need not satisfy its particular caps or its binary collar. Proving the prime-2 wall would need an adaptive reset or a mechanism that handles genuine all-zero parity collars without spending binary ones.

## Importing prime adjacency, rather than merely sieve admissibility

Use [Banks, Freiberg and Turnage-Butterbaugh, Consecutive primes in tuples, Theorem 1](https://arxiv.org/pdf/1311.7003): for a sufficiently large admissible set of distinct offsets in terms of the desired length, some fixed subset of that length occurs as a translated string of consecutive primes infinitely often. Their paper also gives a [bounded-span strengthening of Shiu's congruent strings](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples). Congruent strings alone already make every short parity row zero; the shaped offsets below make the true height large at the same time.

Choose m=K+1, choose k at least the theorem's threshold for m, and take
```
P = product of primes at most k,
D = 2qP,      b_j = D B^j   (1≤j≤k),
```
where the integer B is greater than 2^K+H. The translates x+b_j are admissible: for a prime ℓ≤k all offsets are zero mod ℓ; for ℓ>k at most k residue classes are used. Apply the theorem with leading coefficient 1. Some fixed ordered subset of K+1 offsets is realized on consecutive primes infinitely often. The span is bounded by b_k−b_1 independently of the translate, and all actual half-gaps of this shape are multiples of q.

## Why the whole integer array, not only its parity, is forced

For one cell at difference depth d≥1 in the prime array, unfold every absolute difference using its actual sign (choose either sign at a tie). The result is a signed linear combination of its d+1 input primes, with coefficient sum zero. Each absolute coefficient in position j is bounded by binom(d,j), by path counting, and the coefficient of the final prime is ±1 because it has a unique path. Translation therefore drops out. The final offset b_* has magnitude at least B times every earlier offset in its window, so the absolute combination is at least
```
b_* [1−(2^d−1)/B].
```
Since d≤K and b_*≥DB, this exceeds D·H. The triangle on half-gaps is obtained by dividing the corresponding shifted prime-array triangle by two, so every entry is greater than H. Divisibility by q is also preserved by every absolute fold. The argument applies to every subwindow of every possible selected subset, before knowing which subset the prime theorem realizes.

For the collar convention, take those K half-gaps immediately preceding the appended index j. Its drivers r=0,…,K−1 each lie wholly in that consecutive-prime block and hence have residue zero and true size >H. Appending the next actual half-gap is unrestricted. If desired, take a block one gap longer to constrain that appended gap too. From this fixed shape one gets actual witnesses to whole zero dyadic bands of every fixed length, not just abstract words with a vanishing Pascal tensor.

This does **not** exclude a reset depending on the endpoint, a criterion with prime-adjacency data plus exact height information, or a claim about the distinguished leftmost column. The obstruction is specifically to a *fixed* global reset or fixed-width parity-renewal argument. It is compatible with all leading ones being correct.

## Finite counterpart: a single dyadic band already pays the million-gap wall budget

On the same 1,048,576-half-gap prime prefix, I checked each complete binary dyadic band [b,2b−1] over all eligible j≥2b, with j the zero-based index of the half-gap about to be appended (or j=N at the end). The minima are:
```
b              16       32       64       128       256       512
ones at least   0        2        14       35        91        205
first tight j   44266    799256   117569   481263    477301    667051
```
There are exactly 21 zero bands at b=16 over this prefix and none at b=32. At b=256 the minimum is attained twice. The first tight endpoint starts at prime 7,010,447. This follows by the simple in-place parity replay in the collar note: for every row r in the band, increase the count at j by the row-r bit at column j−1−r. Independently recomputing the six named tight examples as subset zeta transforms of paired raw blocks gives the same minima there.

With the finite reset at 146 and cap 77 **as hypotheses**, the [256,511] band alone supplies the requisite 76 ones everywhere j≥512, with room for fifteen wrong driver reports in this band. More importantly, the data for this certificate need not consist of all 512 raw parity bits individually: it needs precisely the 256 paired XORs between the two adjacent marked blocks, because the subset-zeta transform of those paired XORs is the driver band. This is a different measurement menu, not a new proved optimum. Earlier endpoints still use the shorter certificate or direct checks. The large all-zero prime windows above explain why the same finite rank/length cannot simply be promoted to a uniform theorem.
