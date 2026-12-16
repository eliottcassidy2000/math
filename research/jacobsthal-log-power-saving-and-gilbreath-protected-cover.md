# A logarithmic-power saving for Jacobsthal's function from the survivor bound

Let h(k) be the least length guaranteeing an integer avoiding one prescribed residue class at each of any at most k distinct primes, uniformly over the classes and the translated interval. This is the usual Jacobsthal maximum by CRT. **There is an absolute epsilon>0 such that**
```
h(k) << k^2 / [(log(2k))^(2 epsilon) (log log(3k))^2].
```
This sharpens the stated iterated-log bound in [OpenAI's Jacobsthal paper](https://github.com/openai/math/tree/main/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026), by using its Theorem 1.2 as an input. The extra saving comes from charging the primes just above the paper's cutoff by their reciprocal prime mass, rather than charging every remaining prime at that first rate. The deduction holds for arbitrary prescribed classes, not only divisibility classes of a fixed translate.

## Proof: two costs above the critical cutoff

Write ell=log z and Y=floor(z²/ell²). The cited Theorem 1.2 says that putting *one* arbitrary forbidden class at every prime p≤z leaves at least
```
c0 Y log ell / ell²
```
points in any block of length Y, for absolute c0>0 and all large z. When the original prime list omits some p≤z, add arbitrary classes there to obtain this lower bound for a subset of the original survivors.

Set T=z ell^epsilon for a fixed small epsilon in (0,1). The same upper sieve in a progression used in Section 11.2 of the paper (Lemma 2.3) bounds the number of these survivors in any prescribed class modulo q>z. Precisely, a class has coordinates in an interval of length at most Y/q+1. For any enclosing length J tending to infinity, sieve those coordinates by primes ≤J^theta, for some fixed small theta>0, whenever J^theta≤z. Their steps are units because q>z. The bound is O(J/log J), with absolute constant independent of q and of the classes, including the added ones. For z<q≤T, use J=Y/q+2. Then log J is comparable to ell, uniformly. The combined cost of **all** primes in that band, whether selected or not, is at most
```
C Y/ell sum_(z<q≤T, q prime) 1/q
 <= C' epsilon Y log ell / ell² + O(Y/ell²).
```
Here the classical quantitative Mertens estimate gives sum 1/q=log(log T/log z)+O(1/ell), and log T=ell+epsilon log ell. Constants can be taken uniform for 0<epsilon≤1 because the coordinate lengths are between Y/T and Y/z. In particular choose epsilon small so the loss for the band is at most c0/4 times the stated survivor scale for large z.

For q>T, instead enclose the class in a coordinate interval of length J=ceil(Y/T)+2, even if it is empty or has just one point. This uniform enlarged length is legitimate because the forbidden residue conditions extend in the same coordinate beyond the original interval. It tends to infinity, log J~ell, and J^theta≤z. Every selected q>T therefore costs O(Y/(T ell)). If the entire selected prime list has at most
```
k <= c1 T log ell / ell
```
primes, with sufficiently small absolute c1, the far loss is also at most c0/4 times the survivor scale. The union bound leaves positive stock. There is no independence assumption about these survivors and no uniformity claim about primes in a changing offset pattern.

Thus length Y cannot be covered by that many primes. Given large k, take z=A k (log k)^(1−epsilon)/log log k with sufficiently large absolute A. Then T log ell / ell ∼ A k and Y is of the announced order. Translates and arbitrary residue assignments were allowed throughout. This deduction has not been formalized in Lean; its only deep lower-sieve input is the cited Theorem 1.2, and its upper-sieve input is the progression estimate already used in that paper.

## Application to the marked Gilbreath packet

For the least admissible terminal translation write G=2A for its marked middle gap and H=G(L+10)+190 for its span. As in the [existing lower bound](https://github.com/eliottcassidy2000/math/blob/84c96ce1571309a27e0ce9b3fa05448c2d596774/research/gilbreath-terminal-consecutiveness-crt-budget-and-sieve-expansion.md), any divisor-prime CRT certificate must cover G−1 consecutive integers between two adjacent marks. Using Y comparable to G (with Y≤G−1), the improved bound requires
```
omega(Q) >> sqrt(G) (log G)^epsilon log log G,
log Q    >> sqrt(G) (log G)^(1+epsilon) log log G.
```
Just the medium-band part proves that primes at most c sqrt(G)(log G)^(1+epsilon) cannot complete one gap, even with arbitrary classes. These are constraints on the certificate, not bounds on a particular CRT representative or on actual prime gaps.

## Sharpen the protected cover's upper constant

The [protected random sieve](https://github.com/eliottcassidy2000/math/blob/92fc43e087f423cc68f3477e4c6503b4c9f745f5/research/gilbreath-terminal-protected-sieve-crt-upper-budget.md) gives O(G) primes. Starting the random stage at L rather than L², and averaging the conflicts that this creates, gives a certificate with **at most (exp(−gamma)+o(1))G primes** and **log Q≤(exp(−gamma)+o(1))G log G**.

Fix protected classes at p≤L. Their primorial divides G. The initial surviving unmarked set S0 has size H V(L)+O(L), where V(t)=product_(p≤t)(1−1/p). Choose one protected residue independently at each L<p≤Y1=G/(log G)^3. For u in S0 call p blocked if its residue contains a mark. At all other p, the survival probability is at most 1−1/p; at blocked p it is one. Put B(u)=sum_(L<p≤Y1 blocked at u)1/p. The ratio to the unconditional product V(Y1)/V(L) is at most exp(B(u)+O(1/L)).

For L<p≤L², inclusion-exclusion over the p≤L wheel gives, in any single residue modulo p, at most H V(L)/p+2^pi(L) survivors: each wheel subcondition intersects the p-class in a single class modulo the product. There are at most L+11 blocked classes per p. Averaging B over S0, the weight from these moderate primes is at most
```
(L+11) sum_(p>L) 1/p² + o(1/log L)  <<  1/log L.
```
The accumulated wheel error is negligible because H is exponential in L and 2^pi(L)=exp(o(L)). For p>L² the named-difference argument is already uniform: each nonzero difference between u and a mark is at most H and has O(log H/log L) such distinct divisors. Across all L+11 marks the reciprocal weight is O(1/log L). In particular B is uniformly bounded (sum reciprocals from L to L² is bounded), and its average is O(1/log L), so its averaged exponential is 1+O(1/log L).

The expected unfinished stock is therefore at most (1+o(1)) H V(Y1)=(exp(−gamma)+o(1))G, using log H∼log G∼L and H/(G log G)→1. The first two stages cost pi(Y1)=o(G) primes. Finish each survivor with a distinct prime in (H,3H]; this range supplies (2+o(1))G primes and no such prime hits a different marked offset. Their logarithms are (1+o(1))log G. Choosing one favorable phase gives the claimed certificate bounds. This does not assert consecutive-prime occurrence or prove Gilbreath's conjecture.

Archive transfers: [quartic edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) suggest separating an intermediate scale from the far tail; [guarded computation edits](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) distinguish the budget from its local realization; [the marked Collatz-27 inverse clock](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) suggests charging only overlaps in the actual integer coordinates.
