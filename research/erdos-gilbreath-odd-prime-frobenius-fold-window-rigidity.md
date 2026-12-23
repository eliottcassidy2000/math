# When odd-prime Frobenius survives the absolute difference fold

23 Dec 2026. Follow-up to [odd-prime Pascal bank](https://github.com/eliottcassidy2000/math/commit/6292244301b76b611d57a245171b68fbb029ec0e). This is an exact comparison-chamber theorem, not a proof of Gilbreath or a claim about typical prime gaps.

## Source and motivation

Read the full transfer and rebalancing proof in [crypto-notes 216, transfer.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound/tex/transfer.tex), beyond the previous overview. On the universal cubic cover, replace the private randomness in an entire deck fibre by one uniform variable and a conditional threshold. The same one-dimensional ordering preserves each marginal and does not increase the expected binary cut; the replacement commutes with deck transformations, and locality controls the finite covariance error. Rebalancing pays at most one new cut per additional vertex except a constant initial allowance. The Gaussian wave example is an explicit local rule. This is a useful lesson: a signed/ordered comparison must remain named during folding, not merely counted. Also read [207 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/README.md), whose degree-block rank proof distinguishes a characteristic-two register from a characteristic-three one. Neither full paper nor Lean build claimed here.

Nemenyi's [ordered vs categorical coupling theorem](https://github.com/eliottcassidy2000/math/commit/609493b270163a4775e1cf7d262c412af470a612) gives the immediate question: when does the absolute fold preserve the physical signed Pascal register exactly? Littlewood's [partition/physical rank theorem](https://github.com/eliottcassidy2000/math/commit/ea1d19ba53cced00f55a532895f4a12dfca27931) similarly separates abstract coefficients from constrained reads.

## Model and all-prime rigidity

D is forward difference, (Dx)_i=x_(i+1)−x_i. In a fixed comparison chamber of the absolute iteration, row r is A_r D with A_r diagonal of signs ±1 (choose either sign at ties). Over F_p, p odd prime, call a length-p depth-p target window Frobenius-clean when its coefficient vector vanishes internally and its endpoints are nonzero. Since D kills constants, its endpoint vector is ±(−1,0,…,0,1). **This is a coefficient identity, not accidental equality at a single input.**

A row-constant sign pattern always works by the freshman's dream. Normalize each intermediate sign row by its first sign (a global row reversal only multiplies the final coefficients by −1); the final row needs no test.

Lemma 1: in any clean window, the first two and last two signs of *every* intermediate row coincide. In an endpoint-neighbor coefficient, there are exactly p monotone paths. Its coefficient is a fixed sign times a sum of p numbers ±1. It can be divisible by p only when all p path signs coincide. Moving the unique right step one position across a diamond compares exactly the first two signs in one intermediate row. Reflect for the last two.

Lemma 2: L consecutive clean windows force every intermediate row r≤L to be row-constant on their union. Induct in r. After normalizing previous flat rows, undo the first r−1 differences by signed prefix summation from (−1,0,…,1). At the next undoing, the weights on signs are, up to common sign,

    w_r(i)=binom(i+r−1,r−1),  0≤i≤p−r.

The preimage must sum to zero because it too is a difference-transpose image. Thus each translation j satisfies Σ_i w_r(i) σ_(j+i)=0 mod p. For any r adjacent translations use the alternating order r−1 binomial combination. The polynomial w_r mod p naturally vanishes at all indices −r+1,…,−1 and p−r+1,…,p−1; hence its r−1 backward difference is identically 1 on the whole p-site union. The combined constraint is Σ_(i=0)^(p−1) σ_(j+i)=0 mod p. As p odd, every sign is the same. Consecutive p-site unions overlap and establish the induction.

Lemma 3: in a union of L windows, the two boundary sign blocks in row r (from lemma 1) each have length L+1 and overlap if r≥p−L−1. So those rows too are flat. Combining lemmas gives:

    L≥(p−1)/2 consecutive clean windows force every intermediate row to be flat.

In particular, an infinite strip cannot sustain a nonflat Frobenius-clean fold. This is an unconditional theorem for every odd prime and arbitrary comparison charts.

## Small-prime exact threshold dramatically shorter

Enumerate row-normalized sign charts; for one window lemma 1 allows row length l≥4 to have l−3 free binary choices; for l≤3 all signs equal. Descend from target coefficient vector. The transpose D has image exactly sum-zero vectors and unique preimage w given by w_i=−Σ_(j≤i)b_j. At each undoing choose signs σ and replace b by σ⊙w; discard if sum nonzero. Stop at length two and require ±(−1,1). The counts include all sign patterns, including distinct patterns giving the same coefficients.

|p|single-window charts, row normalized|two adjacent clean windows (all intermediate rows normalized)|
|---:|---:|---:|
|3|1|1|
|5|1|1|
|7|5|1|
|11|89|1|
|13|112490|1|
|17|not enumerated|1|
|19|not enumerated|12|

For p=7, the nonflat point can be an entirely genuine positive-integer absolute fold, not just formal signs. One input is (1,66,132,209,264,354,400,401). Its seven intermediate sign rows are +++++++, ++-+--, +++++, ++--, +++, ++, +. The resulting coefficient vector is (−1,7,−7,−7,7,7,−7,1). Thus mod 7 it is indistinguishable from the ordinary signed Pascal stencil, but the integer coefficients differ sharply. Any finite sign chart is realizable on positive integer input: start at a positive apex, integrate its named signed increments backwards one row at a time, adding enough constant to make every entry positive. Actual consecutive primes are a far stronger input restriction.

A second independent check used a directed overlap graph on all single-window charts, p=3,5,7,11,13. Match normalized right overlap of each sign row to normalized left overlap of its neighbor. For each p the only edge is the flat self-loop. The p=17 result uses direct two-window simultaneous inverse recursion, independent of a single-window census.

## Reproducible integer recursion (pseudocode)

For two windows initialize b0,b1 of length p+2 with endpoint coefficient −1 at index 0,1 respectively and +1 at index p,p+1 respectively. Normalize first sign in each union row. For union row length l, first three and last three signs are each constant by lemma 1, giving max(0,l−5) free signs. If l≤5 all signs are +. Start with one state (b0,b1) of multiplicity one; for l=p+1,p,…,3:

    next = empty counter
    for (b0,b1), mult in states:
        u0 = [-sum(b0[:i+1]) mod p for i in range(l)]
        u1 = [-sum(b1[:i+1]) mod p for i in range(l)]
        for sigma in normalized_boundary_signs(l, width=3):
            a0, a1 = sigma*u0 mod p, sigma*u1 mod p
            if sum(a0)%p == sum(a1)%p == 0:
                next[a0,a1] += mult
    states = next

At termination keep a0 proportional to (−1,1,0) and a1 proportional to (0,−1,1), each by a nonzero sign. Since endpoint coefficients always have magnitude one, merely requiring nonzero proportionality is equivalent. Sum multiplicities. Single-window census uses width=2, one vector, lengths p,…,2; keep (−1,1). This is an exhaustive discrete proof of the rows in the table, not random simulation. For p=17 distinct state counts by decreasing union row length are 1,1,4,20,46,46,20,8,3,1,1,1,1,1,1,1.

## Older archive threads

* [October twisted Pascal Lyapunov tower](https://github.com/eliottcassidy2000/math/commit/23301ce4898f595018eb2c2dbedbb57f4ed7be40): a twisted binomial transform retains the multiplier and coin rather than only endpoint magnitudes. Our signed incidence matrices retain each comparison sign; mod-p cancellation does not identify the integral row.
* [Exact Pascal capacities / circuit interfaces](https://github.com/eliottcassidy2000/math/commit/c9528e08d35e6a49ffb3a2f2babeaa512aa8fb36): literal odd Pascal cells and nested source-preserving inclusion. Our overlap graph tests exact source preservation across successive windows, and has only the flat loop through p=13 despite many individual clean windows.
* [October endpoint versus prefix survival repair](https://github.com/eliottcassidy2000/math/commit/91e91f16be602d97f9cc8cdb306edcfc7055edd4): same coin process but distinct stopping events. Analogously a clean endpoint stencil in one window does not ensure a clean adjacent stencil, let alone a full strip.

## First counterexample to universal two-window flatness: p=19

The simultaneous inverse recursion finds exactly **12** row-normalized charts at p=19 for two windows, of which 11 are nonflat. Three windows have exactly one chart; four also have one. For L windows initialize L vectors supported on j,j+p, use max(0,l−2L−1) free signs (the first and last L+1 signs form constant blocks) and require all L inverse vectors to sum to zero at every step. End with the L consecutive adjacent differences, each up to a sign. For L=3, all counts are one except length16, with two. For L=4 all counts are one. Thus two adjacent windows are sufficient through 17 but not at 19. The exact minimal strip width is three at 19. No claim that all larger primes obey a fixed-width rule.

Correct length-indexed p=19 L=2 sequence: 20:1, 19:1, 18:30, 17:407, 16:2737, 15:7985, 14:12592, 13:9058, 12:4057, 11:838, 10:175, 9:26, 8:9, 7:2, 6:1, 5:1, 4:1, 3:1.

Open next: bound maximum nonflat clean run length beyond p=19; the all-prime bound above is a genuine finite cutoff. More importantly, actual prime-gap folds need not be Frobenius-clean, so this quantifies a failure mode of a possible Gilbreath proof rather than assuming it away.
