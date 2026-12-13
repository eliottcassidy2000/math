# Off-center cooling counts have an exact period and a beta displacement law

Combine the [off-center partition classification](https://github.com/eliottcassidy2000/math/commit/60f921af0bbaf02ceac70b5a8db607f689bf46a7), [Hadamard's independent Mersenne-part form](https://github.com/eliottcassidy2000/abstract-structures/commit/c353bef75b275f91ace4b7299beb3ec61b2183d2/abstract-concepts/gilbreath-off-center-deficit-mersenne-partitions.md), and the [one-endpoint partition law](https://github.com/eliottcassidy2000/abstract-structures/commit/622d7621719c96030b1de3a831cdb76968c15a82/abstract-concepts/gilbreath-one-endpoint-binary-partitions-and-variation-loss.md). Fix t≥3 and set k=t−2, q=2^k, m=q−1. Both endpoints finish at zero, the cap is H, and the input span is (2^t−4)H−2s, with integers 0≤s<H.

**Exact count period.** The off-center word count N(s) is a degree-k quasipolynomial with *least* quasiperiod m·2^(k−1). The leading term is
```
2 s^k / (k! · m · 2^(k(k−1)/2)).
```
Indeed its formal series is 2/[(1−z^m)∏_(j=0)^(k−1)(1−z^(2^j))], the factor 2 for the mirror creases. Partial fractions produce polynomial coefficients on residue classes; the poles at primitive m-th and 2^(k−1)-th roots cannot cancel, so no smaller period is possible. The pole at one has order k+1 and all other poles have order at most k, which gives the displayed term. The valid counts depend on s alone, so every s is represented by some cap H>s without assuming an infinite count at any one fixed H.

**Displacement law.** Choose uniformly among the off-center words and let v be the inward displacement from H (and the reduction of the last driver). The number with given v is twice the coefficient of s−mv in ∏(1−z^(2^j))^(−1). Its leading asymptotic is proportional to (s−mv)^(k−1) for fixed k≥2, uniformly with error O((s−mv+1)^(k−2)); for k=1 the count is constant. Riemann summation then shows that mv/s tends in law to Beta(1,k), with density k(1−x)^(k−1) on [0,1]. In particular, E[v]=s/[m(k+1)]+O(1). This law samples abstract words, not prime diagonals.

**Comparison to centered words.** A centered first fold turns the two prescribed zeros into one upper-endpoint zero on length L/2. Its one-mark deficit is H+s<2H, so the centered count is the coefficient of z^(H+s) in ∏_(j=0)^k(1−z^(2^j))^(−1). Consequently as H,s→∞ with s/H→λ∈(0,1], the ratio of off-center to centered counts tends to
```
(2q/(q−1)) · (λ/(1+λ))^k.
```
For four folds this is at most 2/3 even next to the far edge of the band. The same limit is at most 2/(q−1) for general t. A phase-blind count cannot recover which direction the initial crease shifted, but this comparison keeps the two mirror choices explicitly.
