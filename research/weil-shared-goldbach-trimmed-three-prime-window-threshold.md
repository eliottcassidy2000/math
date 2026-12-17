# Sharp trimmed-window scale for the shared Goldbach summand

Fix one residue class r=0 or 4 mod 6. In the [shared-summand reduction](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md), G(N) counts primes q for which N−q and N+2−q are prime as well. Let S(N) be its predicted three-prime singular series. On a window of H consecutive indices in the chosen progression beginning near T, delete the k−1 largest values of S for a fixed integer k≥1, but divide the remaining sum by the **original** H. For H≤T and T→∞, write L=log log T. The sharp order of the uniform mean threshold is
```
W_k = [L (log log L)^(k−1)]^(1/k).
```
The mean tends uniformly to 3s₂ for H/W_k→∞, where s₂ is the twin singular series. For every fixed c>0, there are windows at H∼cW_k whose mean exceeds 3s₂ by a positive constant depending on c,k. In particular **one deletion lowers the scale from log log T to sqrt(L log log L)**. This is a statement about local sieve weights, not about prime-triple asymptotics.

## Upper bound: common prime factors must pay for a difference

The local roots of the three forms are {0,−2,N} in the other summand's coordinate. In the chosen residue class the product at 2 and 3 is 9/2. At primes p≥5 the generic factor has three distinct roots, and exactly one root merges iff p divides N(N+2). Therefore
```
S(N) = C ∏_(p≥5, p|N(N+2)) (1+1/(p−3))
```
with fixed positive C. Each prime charges a row only once. The 2H integers N,N+2 over the marked progression are all distinct.

Cut the boosting factors at Q=6H+3, writing S_≤Q for the truncated weight (including the fixed C). For a squarefree d supported on 5≤p≤Q, the progression index has exactly 2^ω(d) roots of d|N(N+2). Expanding the product and using the interval residue count gives mean
```
C ∏_(5≤p≤Q) (1+2/[p(p−3)]) + O(log²(Q)/H)
   = 3s₂ + O(1/Q + log²(Q)/H).
```
The finite-product error follows from Mertens' product; the limiting factor is also obtained by the local average in the shared-summand note. Every truncated weight is O(log Q).

For p>Q at most one marked integer in the window can be divisible by p. If u_i is the log boost from these large primes on row i, then
```
exp(Σ_i u_i) ≪ 1+L/log Q.
```
Indeed the product of the 2H marked integers has log-size O(H log T) for H≤T. Split its prime divisors at Y of that size. Between Q and Y, Mertens bounds the product of boosts by O(log Y/log Q); beyond Y the sum of reciprocals is at most log(product)/(Y log Y). Replacing a boost with 1/(1−1/p) has only a summable error in its log.

For any k distinct rows, the product of their full weights is
```
≪_k L [log log(H+16)]^(k−1).
```
The once-per-prime product uses the product of their 2k marked integers, of log-size O_k(log T), so it contributes O_k(L). Every repeated prime divides the product of their pairwise nonzero differences, of log-size O_k(log(H+16)). The same Mertens split bounds one copy of this divisor product by O_k(log log(H+16)); any multiplicity beyond the first is at most k−1. This is where the pair endpoints and the fixed progression matter.

Set aside the k largest u_i temporarily. Any set-aside row that survives deletion of the k−1 largest **full** weights has weight at most the kth largest full weight, controlled by the kth root of the preceding product. On the other rows u_i≤(Σu)/(k+1), and the exponential chord bound gives a bound O_k((1+L/log Q)^(1/(k+1))) for the sum of e^(u_i)−1. Thus the total surviving excess over the truncated weights, and the possible loss of deleted truncated weights, are bounded in magnitude by
```
O_k( [L (log log(H+16))^(k−1)]^(1/k)
       + log Q · (1+L/log Q)^(1/(k+1)) + log Q ).
```
Divide by H. For W_k≪H≤L³ each term is o(1) since log log(H+16)=O(log log L); for L³≤H≤T the first term is O_k(L) and the other terms divided by H are again o(1). This completes the uniform statement.

## Matching CRT windows

Let y→∞, L₀=log y, and z=(log L₀)/(10k); put D=∏_(p≤z)p. Then D=L₀^(1/(10k)+o(1))=o(W_k), and 6 divides D eventually. Select k rows N₀+jD for 0≤j<k. Impose N₀≡r mod 6 and N₀≡0 mod p for 5≤p≤z. Split z<p≤y into k buckets by greedily balancing the sums of log(1+1/(p−3)); the imbalance is O_k(1/z). In bucket j impose N₀≡−jD mod p. CRT supplies N₀ between P_y and 2P_y, where P_y is the primorial. At T=N₀, L∼L₀, and each selected row has weight at least a constant times
```
log z · (log y/log z)^(1/k)  ≍_k W_k.
```
All k rows fit in H∼cW_k progression positions, and one survives deletion. Its truncated weight is only O(log H)=o(W_k). The truncated mean on all rows tends to 3s₂, while erasing k−1 truncated terms costs o(H). Thus the surviving boost supplies positive excess at every fixed c. Nothing here asserts primality of the CRT-selected rows.

## Why the trimmed target is sufficient despite the omitted counts

Partition the progression on a dyadic shell [T,2T] into H-row windows with H≫W_k and H=o(T), and trim the same k−1 **predicted** heavy rows from the actual counts. Across the shell the omitted set has size O_k(T/H+H), allowing a final partial block. The [uniform upper-sieve bound for three signed forms](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md), G(N)≪S(N)T/log³T+1 on this shell, then shows that trimming loses o(T²/log³T) in aggregate. In fact S has bounded second mean (from its two translated divisor products), so the total loss is O_k((H^(−1/2)+(H/T)^(1/2))T²/log³T+T). The same estimate controls the removed predicted counts. This is only a shell-aggregate erasure bound, not a guarantee for each particular short window.

Consequently it suffices to prove the three-prime main term on these trimmed windows, or to prove that their signed errors sum to o(T²/log³T) on each shell. By the original comparison this would settle the twin asymptotic and triangle deficit. The exact trim computation supplies a shorter uniform **predicted** baseline; cancellation for actual G(N) is still open. The [four-prime one-trim method](https://github.com/eliottcassidy2000/abstract-structures/blob/e1a3d1767ca2eb799149e38a2a4fb19175d5c3f4/abstract-concepts/narcissistic-digit-circles-and-trimmed-twin-window.md) has a different scale because its aligned prime can charge twice. The [marked signed-difference comparison](https://github.com/eliottcassidy2000/math/blob/9d91c01f905595974b5338cfd0cca04af9da3096/research/hardy-littlewood-multi-pattern-exceptional-shift-exact-overlap-law.md) likewise keeps repeated local charges tied to consistency of the actual marked offsets.

AI-assisted derivation.
