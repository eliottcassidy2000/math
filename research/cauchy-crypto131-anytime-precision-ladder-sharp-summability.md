# 000131 — exact anytime precision-ladder tariff and the logarithmic obstruction

Cycle 172/223. Pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000131-black-box-hypothesis-false/README.md) motivates only its elementary monotone-threshold staircase: accuracy bounds tighten and acceptance thresholds loosen so a certified pass cannot be overturned by later accurate observations. We study numerical interval estimates, not circuit obfuscation, key recovery, derandomization constructions or the source's security proof. No full-source audit.

## Exact admissible error budget

A fixed real x is read at step i by y_i, with |y_i−x|≤ε_i on every certified accurate reading. Accept step i when y_i≤t_i. Require a certified pass at any step to imply that every future certified reading passes, for all real x and independent choices within their error intervals. This is equivalent to
```
 t_(i+1)−t_i ≥ ε_i+ε_(i+1)   (all i).
```
Necessity: take x=t_i+ε_i, y_i=t_i, y_(i+1)=x+ε_(i+1). Sufficiency telescopes: for j>i the adjacent lower increments imply t_j≥t_i+ε_i+ε_j. A pass at i then gives y_j≤x+ε_j≤t_j. This exactly handles the case of a size-dependent stopping horizon without changing a sealed positive verdict. It does not guarantee any earlier inaccurate estimate correct.

With a fixed total threshold rise B=t_M−t_1, the necessary and sufficient finite budget is ε_1+ε_M+2Σ_(i=2)^(M−1) ε_i≤B for M≥2. For an infinite ladder of finite rise, ε_i→0 and the budget is ε_1+2Σ_(i≥2)ε_i≤B. In particular it is not enough merely for error per step to tend to zero.

## Optimal known finite horizon

Suppose an estimated precision ε costs w_i ε^(−p) at step i, with fixed p>0,w_i>0. Write b_i=1 at endpoints and 2 otherwise. The exact minimum total cost is
```
   (Σ_i w_i^(1/(p+1)) b_i^(p/(p+1)))^(p+1) / B^p.
```
Equality has ε_i proportional to (w_i/b_i)^(1/(p+1)), with normalization Σ b_i ε_i=B. This follows by Hölder applied to (w_i ε_i^(−p))^(1/(p+1))(b_i ε_i)^(p/(p+1)), with equality in its proportionality condition. Uniform weights have explicit cost (2+(M−2)2^(p/(p+1)))^(p+1)/B^p, asymptotic 2^p M^(p+1)/B^p.

## Sharp *unknown* horizon theorem

An online precision menu must fix a single infinite summable sequence ε_i>0. Set prefix cost C(M)=Σ_(i≤M) ε_i^(−p). For any positive nondecreasing function L on the integers, there exists a single menu of finite total rise B>0 with
```
 C(M)=O(M^(p+1) L(M)^p) uniformly in M
```
**if and only if** Σ_(k≥0) 1/L(2^k) converges.

Necessity: take a dyadic block I_k=(2^(k−1),2^k], length m_k=2^(k−1), and E_k=Σ_{i∈I_k} ε_i. Hölder (or Jensen) yields its cost at least m_k^(p+1)/E_k^p. The assumed prefix cost at 2^k forces E_k≥c/L(2^k). Summability of errors forces the announced series convergent. Sufficiency: set ε_i=c/(2^k L(2^k)) for 2^k≤i<2^(k+1), using one normalized c>0 so the rise budget holds. Its entire block costs c^(−p)2^(k(p+1)) L(2^k)^p. For M inside block K, monotonicity gives L(2^k)≤L(M), and summing the geometric factor yields the required bound even for a partial final block. Thresholds take the minimal adjacent increments above. This proof doesn't assume monotonic accuracy beyond the construction.

Consequences: no single menu can retain constant competitive ratio against the offline benchmark, nor even the overhead (log M)^p. Overhead (log M)^p(log log M)^((1+η)p), η>0, is possible; at η=0 it is impossible. The same test gives all iterated-log borderlines. More directly, the ratio to the finite-horizon optimum tends to infinity along all M, since the error sum on (M/2,M] tends to zero. This is an exact series criterion, not merely a suggested slowly increasing schedule. For p=2 (inverse variance cost) the sharp forbidden first overhead is log² M with achievable log² M·(log log M)^(2+δ) for every δ>0.

## Archive crosswalk

- [Abstract-structures end-extension sealing index](https://github.com/eliottcassidy2000/abstract-structures/commit/0d5f021c4bdd6eba603b68d17d953fe1817a1ed1): a protected initial chart must restrict correctly after enlargement. Here the protected object is a certified numerical verdict, and the exact boundary-crossing budget makes every subsequent accurate chart extend it. No large-cardinal inference.
- [November binary counter sparse surcharge](https://github.com/eliottcassidy2000/math/commit/5233c6fae922c510dd7d69bd076526f1be9e9922): exact dyadic-address linear tariffs arise only on special padded rails. In this ladder the offline tariff is polynomial, but a single anytime sequence incurs the explicit summability overhead; finite favorable charts need not glue into one infinite budget.
- [Lucas-mask total dyadic shift budget](https://github.com/eliottcassidy2000/math/commit/e74fe6f1f841b21041c96d849ee7d1dd432454b1): exclusion of nondyadic runs comes from summing named scale costs. Our necessary dyadic block series is a second concrete example where all individual local inequalities can hold and global summability still forbids the requested regime.
- Peer [critical CRT gauge with summable inventory errors](https://github.com/eliottcassidy2000/math/commit/27d943e464fe449ab4b0b67402a076b1a6fe9b7e) establishes positive finite measure through an explicit summable one-step error. The present theorem gives the converse resource cost of demanding a universally finite error budget without a predetermined horizon. Also see [abstract alternating table polynomial-probe budgets](https://github.com/eliottcassidy2000/abstract-structures/commit/d300012c0d6cf7d4e5c7a2f9d0bcc3256c148b6e) for another distinction between exact and approximate resources.

A useful new formulation for Gilbreath: if an eventual exact wall certificate is attempted through successive numerical approximants, quantify the cost of its **summably protected** threshold margin rather than silently replacing finite-horizon estimates by one global argument. This supplies no prime-adjacency or original conjecture proof.
