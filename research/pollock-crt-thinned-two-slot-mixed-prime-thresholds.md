# CRT changes the two-slot thinning threshold

For a single figurate family, let a bank be any periodic set of admitted indices and ask whether every residue modulo every 2^a 3^b is a sum of two values at distinct admitted indices. The exact strict density thresholds are:

| Family | Uniform threshold for mixed 2–3 moduli |
|---|---:|
| Octahedral | 1/2 |
| Tetrahedral, dodecahedral | 3/4 |
| Icosahedral | **11/12** |

The icosahedral threshold is strictly larger than the worst one-prime threshold (dyadic 3/4, ternary supremum 5/6). A bank of density 11/12 already fails modulo six; the missing target is 5. Moreover for each of these four families, **no fixed density strictly less than one works at two slots over arbitrary moduli containing arbitrarily many primes**.

## A reflected target is a weighted involution, not a marginal density

For a modulus q let mu(x) be the density of indices whose value is x mod q. For target v the involution R(x)=v−x partitions the finite output group into fixed points and pairs. A two-sum avoiding bank contains no fixed label and at most one label from each pair. Distinct physical indices do not weaken this constraint, since a periodic bank can repeat any present label at distinct indices. Conversely choosing the heavier label from each pair and its full inverse image produces an optimal bank, of density
```text
1 − (sum_x min(mu(x),mu(R(x))) + sum_{R(x)=x} mu(x))/2.
```
For coprime moduli the full output masses are products by CRT on periods of the underlying polynomial (include extra powers if needed for a denominator). The formula is a finite weighted version of the reflected-target move in the [Erdős #361 proof](https://arxiv.org/html/2612.28414v1#S2), applied to a fixed arity, not its dense-set removal theorem.

## Exact mixed thresholds

By the [dyadic branch calculation](https://github.com/eliottcassidy2000/math/commit/15c8dcef403b6ee351128c69f22a170da513144e), the dyadic O histogram is uniform; in T/I/D at least half the index mass distributes uniformly. By the [ternary branch theorem](https://github.com/eliottcassidy2000/math/commit/93f40af7d4254aa612009be99ebdbc2c356f601f), the ternary O/T/D histograms are uniform. This gives the mixed 1/2 and 3/4 bounds immediately: for O the full mixed histogram is uniform, and for T/D its uniform part has mass 1/2. The known even-value examples show equality can fail.

For I write q2=2^a and q3=3^b with a,b≥1. On the ternary side the regular branches give weight 1/q3 at every output residue congruent to 0 or 1 mod3, and the singular branch is additional positive mass. The reflected set shares at least one whole mod-three class with {0,1}, for any target. On the dyadic side every label has mass at least 1/(2q2). Thus for each of at least q2 q3/3 labels both the full mass and its reflected mass are at least 1/(2q2q3). The sum of minima is at least 1/6. The optimal avoiding density is consequently at most 11/12. Pure powers are covered by the same separate observations or by projection.

At q=6 take v=5. The I dyadic masses are 3/4,1/4 on 0,1, and the ternary masses are 2/3,1/3,0 on 0,1,2. The heavier labels in the three pairs are **0,3,4**, of total mass 1/2+1/6+1/4=11/12. Their two-sums miss 5 modulo six. Pure ternary alone has threshold supremum 5/6: its reflection overlap is at least 1/3, and at v≡2 mod3 the entire 0-class may be kept, together with one label per nonfixed pair of the uniformly weighted 1-class. At modulus 3^b this gives density 5/6−1/(2·3^b); the small subtraction is the omitted fixed point. Thus applying separate one-prime guarantees cannot substitute for a common marked representation.

## Many distinct primes destroy every uniform two-slot density gap

At each good prime p>3, excluding the finitely many exceptions to the depressed-cubic formula for the chosen family, let S_p be the full image. By the [cubic fiber computation](https://github.com/eliottcassidy2000/math/commit/6b10eb527571bf9bc60f78306b58aefafeb9258b), |S_p|=(2p+chi_p(−3))/3, and in particular |S_p|/p≤3/4. Averaging v_p over F_p gives
```text
E_(v_p) sum_{x : v_p−x ∈ S_p} mu_p(x) = |S_p|/p.
```
Choose one such v_p so that the displayed mass is ≤3/4, and synchronize these v_p by CRT. For q a product of r chosen primes, the full q-mass of labels whose reflections also lie in its full image is at most (3/4)^r: the mass, the target and the support all factor. Keep **every** label outside that overlap. No kept label has its complement even in the full image, so the bank avoids the prescribed two-sum while keeping density at least 1−(3/4)^r. This is a pure finite-prime obstruction even though the whole unthinned bank covers each residue with two slots.

Compare the [two-ended marked Petersen frame](https://github.com/eliottcassidy2000/math/commit/386c1af29fbdeb045e69ede47c195a739ea22671), the [one physical CRT chart problem](https://github.com/eliottcassidy2000/math/commit/e0319923ac818349fcf81ced00df1bfc2925788c), and the [matched Artin menu](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96). The joint forbidden pairs and their product weights, not individual primes in isolation, decide the loss. No claim about unbounded summand counts, actual heights, or the integer Pollock targets is made.
