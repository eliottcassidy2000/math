# The truthful-degree frontier for arbitrary fixed error budget

Let D_t(r) be the adaptive no-reread XOR budget after the clean anchor, with r≥3 labels up to global flip and t≥2 possible errors. Put d=t+1 and m=ceil(dr/2). Extending the [two-error frontier](https://github.com/eliottcassidy2000/math/blob/f9bdf2b26ddefbb6282736c55eccaa91b5d79fb5/research/dark-circle-adaptive-two-error-even-exact-truthful-frontier.md), one has
```
D_t(r) ≥ m+t          always,
D_t(r) ≥ m+t+1        when dr is even.
```
In particular, if t is odd then the stronger lower bound applies at both parities of r. Combined with the [linear-overhead construction](https://github.com/eliottcassidy2000/math/blob/06e6568f2771f9f946dcf42630184d8e13ffe35c/research/dark-circle-adaptive-error-overhead-linear-in-budget.md), the additive overhead is Θ(t) uniformly in sufficiently large r for each t. This does not assert the exact constant.

Fix a base word and follow its truthful execution to the first query q attaining minimum degree d. This frontier must exist: before it one can explain the entire truthful transcript by flipping a vertex of queried degree at most t. Necessarily q≥m. The last edge uv has at least one endpoint u of prior degree t. Replay the same prefix but reverse that last answer. Now both the base word with t−1 errors still available and the u-flipped alternative with no errors available are possible. Follow the alternative's truthful replies; the base can imitate its next t−1 answers (whether or not every pair distinguishes them). At least t additional reads are necessary, giving q+t.

If dr is even and q=m, all vertices have degree exactly d and both endpoints had prior degree t. Thus there are two singleton alternatives along with the base word, each alternative having no error available. A fresh pair tests at most one alternative, because only uv tests both and it is already spent. Give the base's truthful answer on the first extra read: at least one alternative remains and the base still has all t−1 errors in reserve. By the previous argument, t additional reads beyond this one are necessary. If instead q>m, q+t already suffices for the stronger lower bound. This argument does not require a fixed initial graph.
