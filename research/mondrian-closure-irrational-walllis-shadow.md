# The Mondrian closure's unique infinite shadow is a Wallis number

Start with [Shannon's transposed three-tile closure](https://github.com/eliottcassidy2000/math/blob/c11300ae133bc1e5d2b514e1c48814525500190a/research/mondrian-infinite-three-tile-closure-ladder.md), including its proof that no newly born tile pair can cause a collision when the seed's largest normalized height is at most (m−1)/m. This note replaces the question “will each old pair ever leave the exceptional band?” by a closed answer for *every rational seed*, not just the published 42-piece input. A seed can still collide at a finite stage.

For m≥3 define F(m)=m(m+2)^2/[(m+1)^2(m+3)]. Starting at pair register S, the closure changes it to F(m)/S and adds three to m. Put
```
R(n) = π n binom(2n,n)^2 / 16^n
C(m) = R(m/2)            if m is even
C(m) = F(m)/R((m+3)/2)   if m is odd.
```
Then C(m) is the **only positive real initial reading staying in the exceptional band forever**, and it is irrational: a nonzero rational multiple of π or of 1/π. In particular **no pair from a rational tiling can remain unresolved forever**. At m=42 the value is approximately 0.9881669301344185. Its exact expression is 21π (538257874440 / 2^42)^2.

## Exact collision thresholds

Let x=m+6k and P_k=product_{j=0}^{k−1} F(m+6j+3)/F(m+6j), with P_0=1. The initial values giving collisions exactly at even step 2k and odd step 2k+1 are respectively
```
E_k = 1/P_k = C(m)/C(x)
O_k = F(x)/P_k.
```
E_k decreases and O_k increases to the same C(m). All thresholds are rational and computable with exact arithmetic; the occurrence of π is only in their joint limit. Consequently the complete forbidden register set is exactly the two disjoint sequences {E_k} and {O_k}. The starting values that need any examination lie in [O_0,E_0]. For a rational register, compute both thresholds until either an equality has been seen or the register is strictly outside their shrinking nested interval. Test only the adjacent threshold on the relevant side after bracketing if using monotone search. Apply this to every original pair; Shannon's new-pair invariant then certifies the entire infinite closure when none hit. This is a decision procedure for a fixed closure and seed, not a polynomial time claim in the bit length of that seed.

## Why the Wallis number appears

Two inversions give S_{2k}=P_k S, and hence S_{2k+1}=F(x)/(P_k S). This proves both thresholds and identifies [O_k,E_k] as the pulled-back band at even step 2k. O_{k+1}/O_k=F(x+6)/F(x+3)>1 while E_{k+1}/E_k=F(x)/F(x+3)<1. Since F tends to one, both sides converge to the same point. The initial value at that point stays inside the odd-step bands too: membership at even step 2k+2 implies membership at all earlier steps by Shannon's outside-band invariant.

The consecutive central-binomial identity gives
```
R(n+3)/R(n) = (n+3)/n × product_{i=1}^3 ((2n+2i−1)/(2n+2i))^2
             = F(2n+3)/F(2n).
```
Since R(n) tends to one by [Stirling's formula](https://dlmf.nist.gov/5.11#E1), the even-start product telescopes to P_k=R(n+3k)/R(n). For odd m just start after the first inversion, so C(m)C(m+3)=F(m). This argument uses no numerical identification of a constant.

For an explicit speed along the index, E_k−O_k=E_k(1−F(x)), with 1−F(x)=(x²+3x+3)/[(x+1)²(x+3)]. Thus the complete unresolved interval has width C(m)/(6k)+O_m(k^(−2)). The central-binomial asymptotic on even x gives the individual leading errors E_k−C(m)=C(m)/(2x)+O_m(x^(−2)) and C(m)−O_k=C(m)/(2x)+O_m(x^(−2)); the same two leading constants follow on odd x from C(x)=F(x)/C(x+3).

Scope: this gives an exact arithmetic test for all future stages of the fixed closure. It does not force any unmarked layout, create a SAT wire, or help infer P=NP. The [continuous-versus-construction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md) distinguishes existence of a limiting exceptional state from a termination certificate; here irrationality supplies the latter. The [reciprocal exterior budgets atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) suggests composing the two inversions before attempting the comparison.
