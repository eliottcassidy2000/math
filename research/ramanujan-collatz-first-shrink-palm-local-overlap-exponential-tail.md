# First-shrink Palm correction: exponential localization in relative word length

2026-12-24. Combine the [cross-depth pair charge](https://github.com/eliottcassidy2000/math/commit/048e2f8dbb85c166c862425deb779e5a438ec576) with the [marked ladder renewal law](https://github.com/eliottcassidy2000/each-problem/commit/795f68b7a32bba22b082c12f4d10a84b95d24cf1), which proves a uniform exponential upper tail for the normalized affine intercept A under the tilted law. This yields a uniform truncation theorem for the **existence constant**, not its evaluation.

Use S_h=3^J/2^h and first crossing R, target Haar Z_3. For M>=1 let G_M count all first-crossing words with A<=M, with no length cap. For a legal word a of length h let G_{M,D}(y,a) count good words legal at y whose lengths are within D of h, including a. Put

    L_{M,D}(R) = sum_{a good} integral_{C_a} 1/G_{M,D}(y,a) dy.

The full union probability P(R)=Pr(N_R>0) satisfies for absolute constants c,C>0,

    | R² P(R) - R² L_{M,D}(R) |
         <= C exp(-c M) + C(1+M) exp(-c D).

Thus the missing constant is reducible, uniformly in R, to a bounded intercept and a bounded **relative length** local Palm statistic. No independence or asymptotic limit for that statistic is claimed.

## 1. Long relative lengths are exponentially negligible

Fix the shorter good word a of length h, J odds. For longer b of length h'>h+D stop at its J-th odd move L=h+d. Necessarily d>=1. By the earlier marked prefix argument, conditional on the cylinder of a, at most 1+(3/2)M2^d prefixes fit at L. Each continuation first crosses the ratio r=R/S_L∈((2/3)2^d,2^d]. The tilted change of measure bounds its *expected* count with length >=m by

    r^-2 P_tilt(tau(log r)>=m).

Here m>D-d. Let mu=(3/4)log3-log2>0, and fix an absolute eta>0 so small that eta log2 < mu(1-eta)/4. For d>=eta D simply use the unconditional first-crossing expectation. Summing (1+(3/2)M2^d)*(9/4)4^-d gives O((1+M)2^(-eta D)). For d<eta D, surviving to m>D-d means the bounded-increment tilted walk at time floor(D-d)-1 stays below log r<=d log2. For sufficiently large D this is at most half its positive mean. Hoeffding bounds the survival probability by exp(-cD). The same geometric sum over all d yields O((1+M)exp(-cD)), with small D absorbed into the constant.

Summing over shorter good words yields

    E number of ordered good pairs with |h'-h|>D
        <= C(1+M)exp(-cD) R^-2.

This is a conditional pair bound retaining the actual shared target cylinder, not a statement about independent tilted paths.

## 2. Exact Palm correction and controlled truncation

For any target with G_M>0 the sum of 1/G_M over its legal good words equals 1. This remains valid almost surely since E N_R<=R^-2. Replacing the denominators by G_{M,D} increases that sum; the difference is at most the number of ordered pairs omitted from these local neighborhoods. Thus L_{M,D} differs from Pr(G_M>0) by at most the above pair bound. Finally Pr(N_R>0,G_M=0) <= E number words with A>M <= R^-2 P_tilt(A>M) = O(R^-2 exp(-cM)) by the uniform exponential tail from the marked ladder proof. This proves the claimed approximation.

The exact same argument applies if length is capped at an arbitrary common H: use the same surviving-word bank and ignore the cap for continuation upper bounds. It complements the [moving integer-window transfer](https://github.com/eliottcassidy2000/each-problem/commit/23d8c7348cd32ae0e6c7a87730b11d7f2f48fdca), [stretched endpoint extension](https://github.com/eliottcassidy2000/each-problem/commit/fa96c3f4c9bb74662cc3660cfabffdcdc35f20ce), and joint forward-word CRT transfer. No all-length upper bound for integers is inferred.

## 3. What the bounded local chart actually reads

At a conditioned word a with (h,J,C_a), use its Haar-uniform endpoint x_a=(2^h y-C_a)/3^J. A nearby b has (h+d,J+j), with |d|<=D and |j| bounded by D+2, since both words have S in [R,1.5R). Their endpoint relation is

    x_b = (2^d/3^j)x_a + (2^d C_a-C_b)/3^{J+j}.

Interpret negative powers rationally, with 2 invertible in Z_3. The ratio S_a/S_b is in (2/3,3/2). With both A<=M, the intercept offset of these endpoint charts has bounded magnitude; at each fixed h+d the candidate integral numerator C_b lies in a bounded number (O(M), with a D-dependent denominator if needed) of residue slots, once the additional ternary digits of the common y are given. For d=j=0 this is particularly transparent: C_b=C_a+k3^J, |k|<=M, and forward parity residues differ by -k modulo 2^h. Existence of a legal b exactly asks whether the corresponding parity-vector word has that integer numerator, odd count and first-hit property. The limiting scalar overshoot and A mark alone need not decide such translated parity-word tests. The open task is a finite-relative-offset **joint parity law** on the Palm ensemble, not another scalar renewal theorem.

Archive lenses: [ordinary ternary collision dimension](https://github.com/eliottcassidy2000/math/blob/c0995c098a4e740a4662a71a06c056659ff795af/05-knowledge/results/ramanujan_collatz_ordinary_clock_ternary_collision_dimension_20261211.md) preserves named sector pairs; [March boundary good-vertex reduction](https://github.com/eliottcassidy2000/math/commit/f22f76c31092bfbf790d177a1c96917ef4ba75c6) asks which witnesses survive restriction; [first-return atom localization](https://github.com/eliottcassidy2000/math/blob/ea527990b8322a229b4172e00a4cfc023ce7ab9f/01-canon/theorems/THM-1770-the-localisation-lemma-as-first-return-renewal-and-the-pair-only-closure.md) separates a localized test from its recurrence. Here the discarded pair configurations have a proved exponential budget. Ordinary Collatz remains open.
