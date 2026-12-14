# Almost every prime prefix has a growing shallow toll in its newest band

Let X tend to infinity, L=log X, and ℓ=log L. There is an absolute c>0 with the following property. For all but o(X/log X) primes p_N∈[X,2X], **every backward path from the half-gap wall apex of that prefix to one of its newest floor(cℓ/log ℓ) gaps pays at least cℓ/log ℓ in integer sibling toll, already in the last O(ℓ) steps near the top**. This concerns a growing number of origins and a growing budget simultaneously, on a relative-density-one set of actual prime prefixes. It does not exclude the exceptional endpoints, the older moving middle, or a near-terminal gap bigger than this toll.

The two inputs are [the inverse-fold shape count and growing prime tuple sieve](https://github.com/eliottcassidy2000/math/blob/8b67220d93c0108dc37ed6ab01e854f5b4a9a393/research/ramanujan_gilbreath_long_early_flat_prime_packets_large_sieve.md) and [terminal-band bookkeeping](https://github.com/eliottcassidy2000/math/blob/4e047362f90036806e000a3fa88504d27cde4519/research/gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md). The latter handles every sufficiently late endpoint for each **fixed** band and budget. The present growing-band result trades that pointwise conclusion for density one; it uses genuine positive tolls, not odd tolls alone.

## A long shallow zero run is very rare

Take R=floor(κℓ) for an absolute κ>0 with κ log 2<1/2, cap M=floor(Lℓ³), and q=ceil(A log ℓ) with a sufficiently large fixed A. Work with ordinary unshifted half-gaps of odd primes. Suppose a right antidiagonal of a half-gap prefix has q successive zeroes at depths t,…,t+q−1 in the range 0,…,R−1. Reversing row t, triangular first contact says its q rightmost entries are all zero: otherwise the first nonzero entry would reach the right diagonal before the stated zero run ends. This is a zero-row constraint on the last t+q gaps. We count packets satisfying it whose t+q gaps are all ≤M.

Specify the first t gaps in at most M^t ways. Each of the q appended gaps must make the new depth-t right diagonal entry zero. A composition of t absolute-value folds has at most 2^t preimages of a prescribed value, so the packet has at most M^t 2^(tq) possibilities. For each word, all s=t+q+1 prime offsets must occur. We may discard consecutiveness once the offsets are specified.

Here is the uniform sieve estimate in this shorter range. For one word let ν(p) count its residue classes at p. [Montgomery–Vaughan's arithmetic large sieve, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2), as in the cited packet proof, gives O(X)/G for translates with those offsets, with cutoff √X. Restrict the product to ℓ⁵<p≤Y=X^(1/(32s)). The unrestricted squarefree weight is ∏(1−ν(p)/p)^−1; the expected log of the corresponding squarefree index under normalized product weights is ≤2s log Y, so at least half the weight is below √X. Each residue collision divides an offset difference of size at most 2RM. Their total loss in log weight is at most
```
binom(s,2) log(2RM)/(ℓ⁵ log(ℓ⁵)) = o(1).
```
Thus log G≥s(ℓ−O(log ℓ)), uniformly for s≤R+1. All translate variables considered are in [X/2,3X] and their required primes are above the sieve primes.

Multiplying by the shape count gives the following log of the count divided by X:
```
t(ℓ+3 log ℓ)+tq log 2−(t+q+1)ℓ+O((t+q+1)log ℓ)
≤ −(1−κ log 2)q ℓ+O(ℓ log ℓ).
```
The seed entropy and the sieve cost for the seed positions cancel at their leading order. Take A large enough to absorb the uniform O-term. Summing over at most R start depths gives at most X exp(−c₀ℓ log ℓ) bad antidiagonal endpoints with cap M.

## Remove the cap for almost all prefixes, then charge every newest-band path

Across [X/2,3X] the sum of the relevant half-gaps is O(X), so at most O(X/M) gaps exceed M. For each new prefix we need only check the last R+B+O(1) gaps, where B=floor(R/(4q))−1 for large enough X. Each excessive gap can spoil at most O(R+B) prefixes. Hence oversize contamination is O(X/(Lℓ²))=o(X/L). Endpoints too near the beginning of the prime-value range to have all the required preceding gaps number O(R+B). The uncapped exceptional zero-run count enlarges by a factor of at most B+O(1) when we demand all right-edge endpoints in that newest band be good. This remains o(X/L).

For a backward route to a gap at most B positions from the newest gap, the right end is removed at most B times, by monotonicity of the two support endpoints. Look only at the last R backward steps, from depth R to depth zero. At most B of them remove the right endpoint. The other steps split into at most B+1 consecutive groups. Within each group, removing the left endpoint keeps the right endpoint h fixed, and the skipped sibling has fixed right endpoint h−1; its depths are successive integers between 0 and R−1. Every q such steps therefore contain a nonzero sibling, because the good endpoint has no q-zero run in those depths. If the group lengths are u_j, the charge is at least
```
Σ floor(u_j/q) ≥ (R−B)/q − (B+1) ≥ R/(2q).
```
Each positive sibling costs at least one; no random model or independence of shapes or paths is used. Since both B and R/(2q) are constant multiples of ℓ/log ℓ, shrinking c gives the stated assertion.

**Scope.** A globally hot terminal arm at prescribed depth can still occur, and the present bound does not say it cannot reach the wall when its seed height grows faster. It gives an almost-all shallow obstruction to *cheap* paths feeding the newest band. It is not a finite verification, a uniform horizontal cooling statement, or a proof of Gilbreath.
