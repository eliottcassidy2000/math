# The exact seam between Erdős 367 and 935, and an unconditional density bound

Use the standard powerful part B₂(m) from the [formal statement of #367](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) and the [formal statement of #935](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean). Put P_k(n)=∏_(0≤i<k) B₂(n+i), Q_k(n)=B₂(∏_(0≤i<k)(n+i)). The [linked ABC dossier](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures) transfers upper bounds using its formal abc input. The following exact reduction and exceptional-set bound need no abc and do not settle the uniform upper bound.

## Read every repeat, not a coarse prime-size bound

For p≤k−1 put
```
N_p(n)=#{ i∈[0,k−1] : n+i≡0 mod p but n+i≠0 mod p² }.
```
Then
```
Q_k(n)/P_k(n) =
∏_(p≤k−1 with at least two p-multiples in the block) p^N_p(n).
```
Indeed if p divides at most one site, applying B₂ before or after multiplying makes no difference. If p divides two or more sites, its entire exponent belongs to Q_k. The only part missing from P_k is one copy for each valuation-one site. A prime p≥k cannot divide two sites. Thus the discrepancy is a periodic marked function modulo ∏_(p≤k−1)p². In particular for k=3 it is exactly 2 at even n and 1 at odd n: the two even endpoints have exactly one valuation-one occurrence.

For every k≥2 the sharp uniform multiplier is
```
max_n Q_k(n)/P_k(n) =
∏_(p≤k−1) p^(ceil(k/p)−floor(ceil(k/p)/p)).
```
A length-k interval contains at most A=ceil(k/p) multiples of p. Their quotients by p form a consecutive block, so at most A−floor(A/p) can avoid zero mod p. This bound is attained for a fixed p: choose the starting residue mod p to achieve A multiples, then vary the starting point by a multiple of p to move their consecutive quotients among all residues modulo p. Choose a start with just floor(A/p) exceptional quotients divisible by p. Since p≤k−1, A≥2 and the seam formula applies. CRT simultaneously achieves every local maximum, periodically. In particular this is an equality, not just a factorial-type envelope.

Consequences: for k=ℓ+1, the weak upper estimates #367(i) and #935(i) are exactly equivalent without abc, by absorbing a fixed multiplicative constant in any positive exponent slack. Their order-n² limsup finiteness is also equivalent for every fixed k, and the k=3 log lower bound for #367 transfers immediately to the unbounded limsup in #935(ii). The established Pell lower result is not new here. For #935(iii), unconditional uniform decay is a different claim: it asks that the product of the valuation-one primes of the block tend to infinity. This would in particular rule out infinitely many blocks all of whose terms are powerful. The exact multiplier identifies the problem but does not imply that decay.

## Unconditional power-saving exceptional count

For fixed k and 0<λ≤k, the number of integer starts X≤n≤2X with either P_k(n)>X^λ or Q_k(n)>X^λ is
```
O_(k,λ)(X^(1−λ/(2k))).
```
Use the bounded multiplier for Q_k and the pigeonhole principle: at least one B₂(n+i) exceeds c_k X^(λ/k). A positive powerful d has a representation d=a²b³ with b squarefree (odd prime valuation at least three uses one cube; the remaining exponent is even). Hence the number of powerful d≤T is O(sqrt(T)) by summing sqrt(T/b³). For any Y≥1 the sum of 1/d over powerful d≥Y is O(Y^(−1/2)), by dyadic intervals. A term n+i≤3X with B₂(n+i)>Y is divisible by a powerful d>Y, and the number of such multiples for each d≤3X is O(X/d), since d≤3X. Summing proves the claimed exceptional bound. In particular #935(iii) holds with power-saving exceptions on each dyadic interval, and #367(i)/#935(i) hold off power-saving exceptional sets for each fixed exponent slack. Neither bound controls all starts.

Three marked archive transfers: [first-hit Collatz carries](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) keep a valuation at its original site; [the repeated-prime square and distinct-prime hexagon](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) separate independent CRT residues from repeated primes on one overlap; [the signed-cycle integral seam](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) separates the exact marked defect from a bound after forgetting the seam. Here the discrepancy can be evaluated exactly at every n without invoking a height conjecture.
