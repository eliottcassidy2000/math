# A protected Rankin cover clears superlinear midpoint windows

In either admissible phase of the [cap-18 Gilbreath packet](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md), let L count the marks in the flat run. There is an absolute c>0 such that, for all sufficiently large eligible L, every integer within radius
```
floor(c L log L log_3 L / (log_2 L)^2)
```
of **every** true midpoint can be made composite with a proper prime divisor at most L, while all marked endpoints are prime. Here log_j denotes the j-fold iterated natural logarithm. This improves the [almost-2L cover](https://github.com/eliottcassidy2000/math/blob/b0dd783e0066f13030212e2e87daa146edcf45cc/research/gilbreath-odd-spacing-small-prime-windows-linear-radius.md) in the same prime-cap model. The whole gap or consecutiveness is not controlled: the spacing A in the existence argument is not bounded in terms of this radius.

The operation is the two-residue [Erdős–Rankin sieve used by Maynard](https://arxiv.org/abs/1408.5110), but the finite set of marked offsets must stay unsieved. We use fixed anchors and omit finitely many small primes, and reserve a positive fraction of the prime bank for assigning the leftover offsets one by one.

## Move to a signed interval of offsets

Write marks as x+2jA+C_j, with even C_j in the fixed set C. The windows about true midpoints consist of forms x+(2j+1)A+c', where intervals of c' are centered in a fixed bounded set. Take x and A odd, so even c' are automatically covered by 2. Set c'=69+2n for the odd c'. For
```
U=c L log L log_3 L/(log_2 L)^2,
y=exp((log L) log_3 L/(10 log_2 L)),   z=L/4,
```
every requested odd offset satisfies |n|≤U once L is large (the actual window radius is floor(U), and the factor two in c'=69+2n absorbs the bounded centers).

For y<p≤z put A=0 and x=−69 modulo p, to cover n=0 mod p; all such primes eventually exceed |69−C_j| and do not hit a mark. For odd p≤y put A=0 and x=−71 modulo p, to cover n=1 mod p, except for the fixed finite set dividing ∏_(C_j in C)(71−C_j). The two anchors are odd while the protected offsets are even, so this product and all the preceding differences are nonzero. At every used odd prime the mark is safe. The same congruence clears all occurrences of its offset, regardless of the gap index.

## Count the unassigned offsets

Apart from n=0, any survivor is either y-smooth in absolute value, or has |n|=kP with P>z prime and k≤U/z. Indeed there are no prime divisors in (y,z], and U<z².

For the smooth case use the elementary Rankin bound
```
Ψ(U,y) ≤ U^σ ∏_(p≤y)(1−p^(−σ))^(−1),   σ=1−log u/log y,
u=log U/log y.
```
Here u log u=(10+o(1))log_2 L. The logarithm of the product is at most log log y+O(u+1): subtract the ordinary prime harmonic sum and split log p into dyadic shells between log y/2^(i+1) and log y/2^i. Each shell has bounded prime harmonic mass by Chebyshev, and on it the extra factor is at most 2^(−i)(u−1) by convexity of exp. The higher powers in the logarithm contribute O(1), since σ tends to one. Thus Ψ(U,y)=o(L/log L); count both signs.

For the other survivors, fix k and a sign ε=±1. On the variable P≤Y=U/k, forbid the zero class at every prime up to Y^(1/100) and also the class kP=ε mod p at the allowed odd primes p≤y, except p|k. The classes are distinct and the second one implements εkP≠1 mod p. As P>z, none of the primes used to check primality can equal P. The dimension-at-most-two upper-bound sieve applies uniformly: its local density is at most 2/p, the sifting limit is Y^(1/100), and a level Y^(1/3) gives a fixed large sieve parameter. The count in each modulus d is Yν(d)/d+O(ν(d)), ν(d)≤2^ω(d); the bounded sieve weights give an error O(Y^(1/3)(log Y)^O(1)), negligible compared with the main bound. This is the standard fundamental-lemma upper sieve (see the sieve preliminaries in [Ford–Green–Konyagin–Maynard–Tao](https://ford126.web.illinois.edu/wwwpapers/primegaps2.pdf)). Its product is bounded by a constant times
```
1/(log Y log y) · ∏_(p|k)(1−1/p)^(−1).
```
The fixed excluded primes only alter the constant. For all k≤U/z we have Y≥z and log Y asymptotic to log L. The divisor expansion of the last product gives
```
Σ_(k≤K) (1/k)∏_(p|k)(1−1/p)^(−1) ≪ log(2K)
```
because Σ_(d≥1) μ(d)^2/(d φ(d)) converges. Summing over k and both signs leaves O(U log_2 L/(log L log y))=O(c L/log L) survivors, in addition to the negligible smooth part.

## Spend the reserve without hurting the marks

There are asymptotically (3/4)L/log L primes in (z,L]. An unassigned odd c' can forbid only O(|C|) reserve primes, because any forbidden prime divides one of the nonzero integers c'−C_i of size O(L log L), while two distinct reserve primes have product ≫L². For c sufficiently small, greedily assign every remaining offset its own allowed reserve prime p, with x≡−c' and A≡0 mod p. The CRT constraints preserve all marked forms. At the remaining primes up to the number of marked forms use their known admissibility (A=0 and an unoccupied residue for x); beyond that count there cannot be a local obstruction. Setting extra moduli here does not assign any auxiliary composite divisor larger than L.

Finally use the same finite-complexity Green–Tao–Ziegler step as in the [fixed midpoint realization](https://github.com/eliottcassidy2000/abstract-structures/blob/8eee01553d0e961b4de7f833ba5da221520dd834/abstract-concepts/gilbreath-true-midpoint-probes-sharp-two-unit-repair.md). Only the marked forms are required prime, and their linear parts (1,2j) are pairwise nonproportional. For each fixed L choose the positive solution with x,A sufficiently large that all windows lie inside their gaps and their assigned divisors are proper. No simultaneous-prime claim is being made for parallel forms. The conclusion is a superlinear composite window in a synthetic packet, not a consecutiveness claim or a proof of Gilbreath.
