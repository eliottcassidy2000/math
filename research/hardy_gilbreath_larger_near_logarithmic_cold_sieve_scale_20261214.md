# A larger near-logarithmic scale for the unconditional cold-prime tail

[Weil's truncated Bonferroni proof](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) gives an unconditional tail at k=floor(log X/(10000 log log X)). The combination of [Lagrange's exact marked sign-wheel bound](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e6f572ff4285d613f43f9d4d7/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) and an unordered counting bound for the sieve terms gives the same tail at
```
k=floor(log X/(11 log log X)).
```
Specifically, the number of starts among primes in [X,2X] with at least k−2 successive changes of magnitude exactly 2 in the full gaps is O(X exp(−k/4)). No bound on the first gap is assumed. This increases the covered run length by a constant factor, not the logarithmic order or a bound on the longest run.

Put L=log X. Split the first gap at G=exp(k/4), charging larger ones by disjoint consecutive-prime intervals as before. The remaining tuples consist of the first gap and one sign word. There are O(G·ρ^k) choices, with ρ=1.229672, and their offset product has log-discriminant O(k³). Use the primes between z=L² and y=L^4.1. Their reciprocal mass is t+o(1) where t=log(4.1/2). Collision charging as in the cited proof costs O(k³/(z log z))=o(k), while the independent-event sum of forbidden probabilities satisfies μ≤(t+o(1))k.

Take the even order r≥2.6k nearest to 2.6k. The Bonferroni tail is at most exp(−(2.6 log(2.6/(e t))−o(1))k). The actual interval-count error has a better bound than (ky)^r: its terms are unordered sets of distinct primes, so for each tuple it is
```
O( Σ_(j≤r) binom(π(y),j) k^j )
 ≤ O((r+1)(e y k/r)^r).
```
To justify the last bound, the function (e y k/j)^j increases on 1≤j≤r for large X. The logarithm of the error is therefore (2.6·4.1/11+o(1))L<0.97L. Union with the exp(O(k)) choices leaves it negligible. Finally t=0.71783979… and the tail exponent is 0.74625280…, both greater than log(ρ)+1/2. Thus the short-gap starts are O(X exp(−k/4)); the large-gap charge has that same size. This is a completely elementary refinement of the finite truncation, not a growing-dimension sieve assumption.

More generally, with k∼cL/log L and desired rate exp(−λk), it suffices to choose a>2 and b>0 with t=log(a/2), cb a<1, and min(t,b log(b/(e t)))>logρ+2λ. This parameter region describes the method, not an impossibility result outside it. It still requires exact step-two gap changes, and does not control arbitrary residue runs or the prime-2 wall.
