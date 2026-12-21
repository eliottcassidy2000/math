# Two endpoint inputs: an exact Gilbreath communication test

## What transfers from Tate

The [Tate divisors preprint, proof sketch and obstruction to exchange](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L270) turns hypothetical nonalgebraicity into growing Brauer classes, then uses a geometric vanishing argument to build tests with a uniform off-diagonal rank loss. Tensor powers amplify this loss. The putative tests would give a low-cost **linear tensor-network** approximation to exchange, contrary to the preprint's bound. An ordinary deterministic rectangle lower bound is a useful analogue, not the preprint's lower bound.

## A complete three-by-three consecutive-prime promise

Write the half-gap row as `(3+6x,3,3+6y)` with independent private x,y in `{0,1,2}`. Only the alphabet, the middle gap and the second prime's residue 187 modulo 210 are public. Exact starting primes are realization witnesses, not protocol inputs or public side information.

| x | y | Consecutive primes | Half-gap apex |
|---|---|---|---|
| 0 | 0 | 30631, 30637, 30643, 30649 | 0 |
| 0 | 1 | 4591, 4597, 4603, 4621 | 6 |
| 0 | 2 | 16561, 16567, 16573, 16603 | 12 |
| 1 | 0 | 58549, 58567, 58573, 58579 | 6 |
| 1 | 1 | 293749, 293767, 293773, 293791 | 0 |
| 1 | 2 | 917869, 917887, 917893, 917923 | 6 |
| 2 | 0 | 846457, 846487, 846493, 846499 | 12 |
| 2 | 1 | 187477, 187507, 187513, 187531 | 6 |
| 2 | 2 | 561277, 561307, 561313, 561343 | 0 |

The first difference row is `(6x,6y)`; the apex is `6|x−y|`. In particular its parity is constantly zero, while its zero predicate has matrix I₃. Each pair of diagonal inputs sharing a transcript would force the corresponding crossed inputs to share it as well: induct on the bits of a deterministic protocol, each depending on just its speaker's input and the shared transcript. Even if Bob alone outputs, keeping his input fixed at one diagonal value gives a wrong result on one cross. Therefore at least three leaves are needed, hence at least two bits worst case. Alice sending x in two bits attains this and even lets Bob recover the full apex. This is an exact deterministic result for the stated promise, not a randomized lower bound.

At depth d≥2 the same identity holds on the model half-gap row `(B+Hx,B,...,B,B+Hy)` with d+1 sites and nonnegative x,y: two isolated boundary values Hx and Hy descend along the two extreme rays, meeting only at the apex. For an alphabet of size M the same proof gives ceil(log₂ M) exact deterministic bits with Bob output. Only the size-three depth-two rectangle has been certified here on actual consecutive primes. In particular, all nine cells being realized does not imply the actual first-prime wall has independent inputs. Publicizing the exact core prime would change the promise: its consecutive neighbors are unique.

Replay: for each table row check every integer in the closed endpoint interval by trial division through its integer square root; the prime list is precisely the displayed four. This tests 387 integers counting across rows.

## Chan–Pak: a cut where the resource can be defined exactly

Consider Hamilton counts in a fixed tournament construction. Restrict attention to cycles that decompose at a specified cut into spanning disjoint directed path covers, with k named entry and k named exit ports on each shore matched in reverse type. Keep only the path covers with no internal cycles and in which each entry is joined to one exit. Label both port sets by [k]. If the two shore matchings are permutations α and β, the union has as many directed cycles as αβ has permutation cycles. Thus the compatibility tensor is `K[α,β] = 1[αβ is a k-cycle]`. The joined Hamilton count is the nonnegative integer contraction `aᵀ K b` of the multiplicities of realizable shore covers.

Over C, K has rank `binom(2k−2,k−1)`: inverting column labels makes it convolution by the class indicator of k-cycles. The class sum is scalar on each irreducible block, nonzero exactly where the irreducible character at a k-cycle is nonzero. By Murnaghan–Nakayama those blocks are exactly the hooks, of dimensions `binom(k−1,j)`, each contributing its dimension squared in the regular representation. Sum by Vandermonde. In particular the rank at four ports is 20, not 24. This is an exact linear interface for this restricted seam, not a communication lower bound for arbitrary terminal-count protocols or a proof of count coverage.

The target for a Tate-style transfer is a theorem turning a genuinely missing Hamilton count into a forbidden low-cost representation in a specified model. Neither unrestricted terminal-register decoders nor the restricted seam rank by itself gives that implication. At the Gilbreath wall the analogous missing step is to use a hypothetical first failure to produce a protocol on legal crossed prime windows, not just on arbitrary half-gap words.