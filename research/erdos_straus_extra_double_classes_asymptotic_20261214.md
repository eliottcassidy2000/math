# Count the extra doubled Type II classes, not just their rows

In the [reverse Pell atlas](https://github.com/eliottcassidy2000/math/blob/5a66eb9e28ee741a45a8eb6eb24358232d205f16/research/erdos_straus_reverse_pell_collision_atlas_20261214.md), let C_m(K) count nonordinary doubled classes as pairs (Y, residue modulo mY−1) with Y≤K, for fixed m≥4. Put a=m^(−5/3). Then

```
C_m(K) = a K^(1/3) [(log K)/3 + log a + 2γ − 1]
         + O_m(K^(1/5) log(2K)).
```

Indeed the odd ladder j=3 visits Y=d(1+md)(2+md) for positive multiples d of m. Each seed contributes exactly τ(d/m) distinct doubled classes. Higher odd ladders j≥5 each have at most a constant times K^(1/j) allowed seeds (in the variable d/m), again with weight τ(d/m). No classes are double-counted even if different ladders share a row: at most two divisors share a class, so the class fixes its pair, its gcd and hence the weight and integral height of its unique marked descent. The j=1 pair is a different descent length and is therefore excluded.

The cubic cutoff in e=d/m is e≤aK^(1/3)+O_m(1). The divisor hyperbola formula ∑_{e≤T}τ(e)=T log T+(2γ−1)T+O(√T) gives the displayed main terms. The j=5 contribution is O_m(K^(1/5)log(2K)); j≥7 contributes O_m(K^(1/7)log²(2K)), which is absorbed. Here j=O_m(log(2K)) follows directly from the marked recurrence. The corresponding number of exceptional *rows* has main term aK^(1/3) with error O_m(K^(1/5)), since coincidences remove at most the number of higher charts.

There is also a convergent density budget: in normalized Haar measure on profinite units, the total expected count of nonordinary double rows is finite. Each class has probability 1/φ(mY−1), and the series converges by the displayed count and the elementary bound φ(n) ≫ε n^(1−ε), for any ε<2/3 (from the product over prime factors of n). No independence of rows is needed. This is a statement about congruence classes in the profinite model, not about a first witness, prime-size uniformity, or unrestricted Erdős–Straus.
