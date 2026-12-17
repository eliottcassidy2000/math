# A small scaled Pascal copy fills exactly the ordinary tube

Let C be the nonnegative [Pascal slack amplitude set](https://github.com/eliottcassidy2000/math/blob/a0a617310d99386b9f06f73943be5875e41f13d2/research/weil-gilbreath-pascal-slack-amplitude-factorial-digit-threshold.md), let L=diam C, and let C_n be the tail starting with the nth digit. The [synchronized-tail proof](https://github.com/eliottcassidy2000/math/blob/a9e5bb32e398018a96ab2997d370113226a8d7b4/research/weil-gilbreath-pascal-slack-two-scale-sums-eventual-interval.md) gives finitely many components for every nonzero scale. An asymmetric pairing of tail levels gives the following stronger statement for all sufficiently small λ>0:
```
C+λC = C+[0,λL].
```
In particular **exactly** the gaps of C longer than λL survive. This is a set equality, not only an equivalence of tube volumes.

Write U_n=diam C_n=(n−2)K_n+T_n and δ_n=K_n−T_n as in the [gap profile](https://github.com/eliottcassidy2000/math/blob/4fa29556b672056e214c3a7866a1bdf1db236378/research/ramanujan-gilbreath-pascal-slack-exact-gauge-and-microscopes.md). We use T_n∼K_n, δ_n∼(1−1/e)K_n/n and eventual strict decrease of δ_n (successive K ratios are asymptotic to 1/n). Pick the last n such that U_n≥λL. Then U_(n+1)=T_n<λL, and n tends to infinity as λ decreases. The largest bounded gap of C_n is δ_n, hence is strictly smaller than λL. Conversely every bounded gap of λC is shorter than λL≤U_n.

In the level-by-level gap presentation on C_n, when a level-j gap is cut each adjacent bridge extends for at least one full level-j child length T_j. This is valid even if some same-level gaps have already been cut: each adjacent child interval remains intact. Thus the thickness is at least inf_(j≥n) T_j/δ_j, which tends to infinity. The same presentation gives C positive thickness since every ratio is positive and the ratios tend to infinity. Scaling and reflection preserve thickness. For any t in the interior of [0,U_n+λL], the hulls of C_n and t−λC overlap, neither set fits a bounded gap of the other by the strict diameter comparisons, and neither fits an exterior gap by hull overlap. For sufficiently small λ their thickness product exceeds one. [Newhouse's gap lemma, as stated by Astels](https://www.maths.tcd.ie/EMIS/journals/ERA-AMS/1999-01-015/1999-01-015.tex.html), therefore gives t in C_n+λC. Both endpoints occur as well.

It follows that C_n+λC fills [0,U_n+λL]. But C_n+[0,λL] fills the same interval simply because every bounded gap of C_n is shorter than λL. Use the finite digit prefixes before n to translate this equality to the whole set.

For small λ let N be the last stage with δ_N>λL. The strictly surviving gaps are precisely those of stages 3,…,N: earlier exceptional finitely many stages eventually have gaps much greater than λL. The level-N cylinders number (N−1)!, and each hull expands by λL, with surviving gaps separating the expansions. Hence the full sum has **exactly (N−1)! components** and length **(N−1)!(T_N+λL)**. By the factorial weight profile, N∼log(1/λ)/log log(1/λ), markedly earlier than the λ^(−1/2) threshold for synchronized tails. There is no contradiction: here one summand keeps its entire digit sequence while the other is replaced by a suitably chosen tail.

This concerns the slack encoding only, not the behavior of actual prime folds.
