# Two balanced root pairs first appear at the sharp q^(1/4) slack

[Euclid’s tight-shore bound](https://github.com/eliottcassidy2000/math/blob/98c30c02c5048df1d8faf0838dc835a95c388477/research/twin-chowla-tight-shore-pool-two-use-visibility.md) rules out a second unordered root-factor split at sufficiently small caps. Both constants in its factor-pair obstruction are sharp, even along squarefree moduli. This prices *two eligible factor pairs*, not three uses of the same live prime.

Let R₂(q) be the smallest cap on both members of a root-factor pair admitting at least two distinct unordered coprime pairs of odd product q. Their sums are integers in [2√q, R₂+q/R₂]. Distinct pair sums differ by at least 4 if q≡1 mod 4 and at least 8 if q≡3 mod 4 (respectively they lie in the q+1 lattice modulo 4 or 8). Thus (R₂−√q)²/R₂ is at least 4 or 8. At the q^(1/4) scale this gives constants 2 and 2√2.

## Two explicit sequences

Choose four pairwise coprime odd factors a,b,c,d and set q=abcd. The two splits are (ac,bd) and (ad,bc); their sums differ by (b−a)(d−c). The larger member of either split is bounded by R=bd in the families below.

* **q≡1 mod 4.** Take a=t, b=t+2, c=t+4, d=t+6 with odd t not divisible by 3. Pairwise coprimality follows from the differences 2,4,6. The pair sums differ by 4 exactly, while ad−bc=−8. Then R−√q=2t+O(1), and q^(1/4)=t+O(1). An example is q=36,465, with splits (165,221) and (187,195).
* **q≡3 mod 4.** Take a=t, b=t+2, c=2t+1, d=2t+5 with odd t, t not divisible by 5 and t+2 not divisible by 3. The only cross-coprimality checks beyond parity reduce to gcd(t,5) and gcd(t+2,3). The sums differ by 8 exactly, while ad−bc=−2. Now R−√q=4t+O(1) and q^(1/4)=√2 t+O(1). An example is q=1,155, with splits (21,55) and (33,35).

In each family the smaller pair sum is at distance o(1) from 2√q: it is ad+bc, and the difference of these factors is bounded. Thus the interval-length lower bound is tight at leading order. Squarefree examples occur with positive parameter density in both sequences. Each odd prime forbids at most four residue classes modulo its square among the four linear factors. The additional restrictions at 3 and 5 still leave a class (at most p more classes are excluded by a mod-p restriction); everything is odd. A finite CRT cutoff gives a positive product, and the large-square integer count O(T/M+√T) after a fixed cutoff M completes the sieve. Therefore along squarefree subsequences the ratio (R₂−√q)/q^(1/4) approaches 2 and 2√2, respectively.

Compare [sharp cubic reuse with primitive gates](https://github.com/eliottcassidy2000/math/blob/9242023cde7235b606c0f6fc28612cfd732da11d/research/hardy-twin-pooled-same-shore-sharp-privacy-with-squarefree-gates.md). Pair admissibility is a statement about the capped root bank; it does not promise a live prime realizing all those addresses in one octave, or deterministic sign cancellation.
