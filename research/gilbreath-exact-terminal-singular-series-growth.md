# Singular-series scale of the exact cap-18 Gilbreath terminal

Take the [exact ten-offset packet with the closing strip](https://github.com/eliottcassidy2000/math/blob/25636b24ff19a8f00ba628ad82ad8aa497b4e3e1/research/gilbreath-exact-terminal-wheel-primorial-or-double.md) at depths 0 mod 8. For its L middle marks let A be the least locally admissible positive translation. The **singular series of the full L+11 required marks** is, as L tends to infinity along this phase,
```
𝒞 (e^γ log L)^(L+1) exp(−(1+o(1))L/log L),
𝒞 = 2^10 · product_(p odd) (1−ν_C(p)/p)/(1−1/p)^10,
C = {0,4,18,34,70,102,130,150,174,190}.
```
The asymptotic statement here is for the local Euler product, not for occurrence of a prime tuple, and in particular not for consecutive-prime occurrence.

Below and at L, every odd p divides A and sees exactly the ten-offset set C, with collisions accounted for by ν_C; at 2 all actual offsets are even. The local product there is exactly
```
[product_(p<=L)(1−1/p)]^(−L−1) · 2^10
 · product_(3<=p<=L) (1−ν_C(p)/p)/(1−1/p)^10.
```
The constant converges absolutely; only a finite set of p divides any pair difference of C. The exact collision list (p,ν_C(p)) is (3,2),(5,4),(7,5),(11,6),(13,6),(17,7),(19,9),(29,8),(31,9),(43,9),(73,9). This list gives the finite correction relative to the usual ten-point Euler factors.

For L large, A is P or 2P (P the odd primorial through L), and the total packet span is O(LP). The middle marks alone occupy L different residues at every p>L. To avoid incorrectly replacing the local tail by a continuous integral next to the singularity, split at L². For L<p≤L², write s=p−L. The log summand with ν=L+11 differs from the actual log summand by O(1/s) once s≥22, since L≤ν≤L+11. The total error in this substitution is only O(log L), by summing over all integers; the first 21 possible primes have O(log L) aggregate error by admissibility. Changing the reference model thereafter from L+11 to L changes the *whole normalized summand* by O(L/(p(p−L))) for p≥L+22, whose sum is O(log L). For p>L² and p not dividing any pair difference, the log factor is O(L²/p²), negligible against L/log L. For primes >L² dividing some difference, only the collision correction remains to be added. A pair difference has logarithm O(L) so has O(L/log L) such prime divisors, and its factors at those primes contribute at most O(1/(L log L)) per pair by the crude p>L² bound. Summing over all pairs gives O(L/log L), which would not yet prove the stated leading term. To recover a smaller error, use cutoff L³ instead of L² in both steps. Then the collision sum is O(1/log L), and the intermediate O(log L) error is unchanged. The same estimates give
```
log tail = sum_(p>L) [log(1−L/p) − L log(1−1/p)] + O(log L).
```
With the prime number theorem and a cutoff 1+ε<p/L<T, the normalized sum tends to the integral
```
∫_1^∞ [log(1−1/t)+1/t] dt = −1.
```
For the lower endpoint, split off p−L≤L/(log L)^3, which costs O(L/(log L)^2) by counting integers and the bound O(log L) per term. On the remaining lower tail the quantitative PNT permits partial summation with error O(L·log log L·exp(−c√log L)); its integral is O(ε|log ε|) after normalization. At infinity, the usual prime counting bound and the O(t^(−2)) integrand give O(1/T). **This establishes log tail = −(1+o(1))L/log L, not a multiplicative 1+o(1) asymptotic of the singular series.** Likewise strong Mertens gives log of the small-prime factor (L+1)(γ+log log L)+o(L/log L). See [quantitative PNT and Mertens estimates](https://jep.centre-mersenne.org/item/10.5802/jep.317.pdf#page=36). No relative-error conclusion is imposed on the exponential.
