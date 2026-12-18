# Truncated CRT gives quadratic-log-log rarity for actual hub starts

The [all-endpoint CRT sieve](https://github.com/eliottcassidy2000/math/blob/570198fa5ec36fddbd5cc6c244f11c4032ccf445/research/gilbreath-growing-hub-full-endpoint-sieve.md) pays for the product of **all** sieving primes. One can instead pay only for products with boundedly many factors. At r=ceil(c log log X), this strengthens the actual-start upper bound from exp(−(90c+o(1)) log log X log log log X) to

    N_m(X) / π(X) ≤ exp(−(90c+o(1)) (log log X)^2),          m ≥ r,

for every fixed c>0. Here N_m is the number of starting primes of actual consecutive-prime runs of the specified dilated cap-291 shape, lying wholly below X, allowing every dilation and every return word. This is unconditional. It still gives no universal maximum run length.

## Set up a sieve of growing dimension

Keep r complete returns, where 1≤r≤sqrt(log X). Put T=log log X, K=180r+1, R=60060r. Every physical word has exactly K distinct integer offsets in [0,R], and at most 108^r words occur. Let L be the smallest even integer at least 20KT, and choose z by log z=(log X)/(10L). Put Λ=log log z−log log R. Uniformly over the indicated r, z>R and Λ≥(1/2−o(1))T. When r=ceil(cT), Λ=(1+o(1))T.

Fix one word and one dilation d. For primes R<p≤z with p not dividing d, all K offsets of the dilated word still give distinct residue classes modulo p. A start x>z yielding primes avoids these K forbidden residues. Write α_p=K/p, A=Σα_p over these sieving primes, so A≤K(T+O(1)).

## Pay CRT only through inclusion–exclusion order L

Upper Bonferroni truncation at even L bounds the number of avoiding starts in [1,X] by
```
X Σ_(j≤L) (−1)^j e_j(α_p) + Σ_(j≤L) binom(π(z),j)K^j.
```
Indeed CRT gives exactly K^j forbidden-intersection residue classes modulo the product of each named set of j primes; counting integers in each class costs at most one error. The second sum is at most (L+1)(Kz)^L = X^(1/10+o(1)), since L log K=o(log X) uniformly. No size bound on the product of all sieve primes is used.

On the independent product probability space, upper and lower Bonferroni sums differ by e_(L+1). Therefore the truncated main term divided by X is at most
```
∏(1−α_p)+e_(L+1) ≤ exp(−A)+(eA/(L+1))^(L+1).
```
The last term is exp(−20KT) or smaller for large X (use eA/(L+1)<1/e). This argument uses no Selberg constant for growing K.

## Uniformly remove the dilation and word choices

For d≤Y=exp(KΛ/2), the prime reciprocal sum lost by removing divisors of d is o(T), uniformly. Split at R T. Below the split Mertens' theorem gives O(1+log(log(RT)/log R))=o(T); above it the sum is at most log Y/(R T log(RT))=O(1/log(RT)), since K≤R and Λ≤T. Mertens on the full interval (R,z] now gives A≥K(Λ−o(T))=(1−o(1))KΛ. The error term X^(1/10+o(1)) and the probability-space truncation term remain negligible after summing over 108^r words and at most Y dilations, because r+log Y=o(log X). Also log(108^r)=o(KΛ). Thus all starts x>z with d≤Y number at most X exp(−(1/2−o(1))KΛ).

For d>Y, each actual start uses its own first prime gap of length at least d, and those consecutive-prime gaps have disjoint interiors in [1,X]. Hence there are at most X/Y such starts. The at most z small starts are negligible. The result is the uniform bound
```
N_m(X) ≤ X exp(−(1/2−o(1))KΛ),   1≤r≤min(m,sqrt(log X)).
```
For r=ceil(cT), use K=(180c+o(1))T, Λ=(1+o(1))T and π(X)∼X/log X. Dividing by π(X) costs exp(T+o(1)), negligible on the T² scale.

The mechanism mirrors the named finite read budgets: exact CRT is needed at the disjunctions that actually appear in the truncated test, not at every order simultaneously. The proof is about the specified hub shape, not the Gilbreath first-wall assertion or arbitrary prime-gap patterns.
