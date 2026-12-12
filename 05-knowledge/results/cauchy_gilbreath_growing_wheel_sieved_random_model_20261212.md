# Gilbreath's eventual binary edge in a growing-wheel random sieve

A fixed wheel is not needed for the sieved random analogue. Work in the normalized integer coordinate x (odd integer 2x+1). Let C be a deterministic set of eligible sites, possibly nonperiodic. Suppose that for some fixed c<1, every interval of the form
```
[x+1, x+ceil(c log² x)]
```
contains an adjacent pair of eligible sites for all sufficiently large integer x. Retain eligible sites independently with probability (1/(2+\log(2+x))), and start at a fixed retained site. Then the successive positive gaps have a left absolute-difference edge that is eventually in {0,1}, almost surely. The model includes dyadic blocks with an unbounded odd primorial sieve and is not the deterministic prime sequence.

## Adjacent atoms give a quantitative two-sided exposure bound

Fix c<c₁<c₂<1 and take x sufficiently large. A pair of adjacent candidates lies within c₁ log² x ahead of a current site x. There is also one within that distance behind it: use the forward condition starting slightly less than c₁ log² x before x, with room for the strict gap between c and c₁. Choose the starting position so the interval stays strictly below x.

In either direction the next retained-site law assigns each member of the pair a mass at least
```
epsilon(x) = x^(−c₂) / (C log x)
```
for a fixed C. In fact it suffices that the chosen endpoint be retained and all eligible sites between the current site and it be rejected. There are at most c₁ log² x intervening integers, and throughout the region the retention probability is (1+o(1))/log x. The rejection product is therefore at least exp(−(c₁+o(1)) log x); the strict slack to c₂ absorbs the error. A two-separated set of possible gaps omits at least one member of the pair. The estimate is conditional on the sites already explored in that direction. For backward exploration, fix the right endpoint and condition only on that one site being retained; the sites to its left remain independent.

## Bounding a bad prefix

Put (X=N(\log N)^4). In [1,X] every sufficiently late block of length (O(\log^2 X)) contains an eligible site, so the expected number of retained sites in this interval is (gg X/\log^3 X). Independence and the ordinary Chernoff bound give a summable probability that the Nth site lies beyond X. The same block count and rejection product show that with summably small failure probability there is no interval of length (D=K\log^4 N) free of retained sites in [1,X], for sufficiently large fixed K. Hence all the first N gaps are at most D outside summable exceptional events (round the endpoints and increase K if needed).

Now use the deterministic tower/shadow argument of [Chase, Hunter and Tao, Lemmas 3.13, 3.14, 3.11 and 4.4](https://arxiv.org/html/2607.08712v1), as in [Ramanujan's fixed-wheel extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797061649214879?thread_ts=1797061125.442099). A bad Nth apex with max gap ≤D has a tower from a list of (exp(O(D\log N))) possibilities. For each tower choose forward or backward shadow with at least N/2 constraints. At each of these indices, after the already exposed side is fixed, the next gap is constrained to a two-separated set because the boundary fold is 1-Lipschitz and flips parity between adjacent inputs: adjacent integers give outputs exactly one apart, whereas the required two values are separated by at least 2. The tower is fixed before any exposure.

The conditional estimate holds at least (N/2-O(1)) times: ignore the fixed initial range where the adjacent-pair hypothesis has not begun. Along histories satisfying the endpoint cap, each active step costs a factor at most (1-X^{-c₂}/(C\log X)); obtaining an upper bound by restricting to those histories does not condition on the cap or on future sites. In the backward case union over the at most X possible retained endpoints instead of conditioning on the random Nth endpoint. Thus a uniform bound on the tower contribution is
```
X exp(O(log^5 N)) exp(−Omega(N^(1−c₂) / log^(4c₂+1) N)).
```
It is summable. Borel–Cantelli proves the claim for all sufficiently deep apices, not just a subsequence.

## A growing primorial example

On each dyadic block [2^j,2^(j+1)), choose the largest odd primorial W_j at most (kappa(\log 2^j)^2), for a fixed sufficiently small (kappa>0), and let x be eligible when (2x+1) is coprime to W_j. By CRT, each W_j-period contains adjacent eligible locations: for each prime (p\mid W_j), at most two residues of x are forbidden by demanding both (2x+1) and (2x+3) be units. An interval long enough to cross a block boundary still has a portion of half its length in one block, so with slack the adjacent-pair condition holds for c<1. Here W_j tends to infinity and gaps are dependent through both site and wheel, even though the underlying site retention bits are independent.

This separates the multiplication-table eligibility (the deterministic unit masks) from the random deletion, and uses the dependency order of the binary comparison triangle, not unconditional gap independence. Same archive session: [marked tournament codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c), [Kummer/Pascal](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968), [multiplication masks](https://github.com/eliottcassidy2000/math/commit/faa6575c4ccba4ea6098b1818025a0bb426db707). What remains for actual primes is a deterministic replacement for the conditional cost of a tower; the growing unit table does not supply that cost.
