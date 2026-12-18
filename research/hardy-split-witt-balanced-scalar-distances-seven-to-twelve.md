# Optimal scalar quartet distances on seven through twelve names

Extend the [six-name balanced denominator theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38558c50739781773897e9eac3f633936712e137/sources/split-witt-six-mark-balanced-scalar-quartet-distance.md). For n=7,8,9,10,11,12, the largest scalar distance in the full signed quartet register with one common denominator matching per quartet is respectively **13, 20, 28, 37, 48, 60**. These are for two independent scalar faults per quartet, not the one-symbol-per-quartet model.

Write D=binom(n−2,2), b_e=the number of denominator matchings using named pair e. A single pair change has scalar weight D+b_e; the isolated pair collision realizes this at any prime p≥n. Double-counting gives mean b_e=2 binom(n,4)/binom(n,2)=D/3. The universal upper bound is D+floor(D/3). For n≥7 all non-single-pair differences have at least (n−3)² changed quartet symbols by the [second-distance gap](https://github.com/eliottcassidy2000/math/blob/8d475de59912a31a575770dc92e8014a48b76499/research/heraclitus-signed-quartet-code-second-distance.md), which is strictly larger than D+floor(D/3). Hence for any denominator assignment on n≥7 the exact scalar distance is D+min_e b_e. Achieving the universal bound is a purely combinatorial denominator-load problem.

## Cyclic witnesses

Labels are base twelve (letters a,b below replace 10,11). Each token lists one quartet and its two baseline pairs. Translate the entire token modulo n, deduplicating identical quartet assignments. These witnesses balance every edge load to floor(D/3) or ceil(D/3).
```
7: 0123/0123 0124/0124 0125/0125 0134/0314 0135/0513
8: 0123/0123 0124/0124 0125/0125 0126/0126 0134/0314 0135/0513 0136/0613 0145/0415 0146/0614 0246/0426
9: 0123/0123 0124/0124 0125/0125 0126/0126 0127/0127 0134/0314 0135/0135 0136/0316 0137/0713 0145/0415 0146/0614 0147/0417 0157/0715 0246/0246
10: 0123/0123 0124/0124 0125/0125 0126/0126 0127/0127 0128/0128 0134/0134 0135/0135 0136/0316 0137/0317 0138/0318 0145/0415 0146/0416 0147/0714 0148/0814 0156/0615 0157/0517 0158/0815 0168/0816 0246/0246 0247/0247 0257/0257
11: 0123/0123 0124/0124 0125/0125 0126/0126 0127/0127 0128/0128 0129/0129 0134/0134 0135/0135 0136/0136 0137/0317 0138/0318 0139/0319 0145/0415 0146/0416 0147/0417 0148/0418 0149/0419 0156/0516 0157/0517 0158/0815 0159/0915 0168/0816 0169/0916 0179/0917 0246/0246 0247/0247 0248/0824 0257/0257 0258/0258
12: 0123/0123 0124/0124 0125/0125 0126/0126 0127/0127 0128/0128 0129/0129 012a/012a 0134/0134 0135/0135 0136/0136 0137/0137 0138/0138 0139/0319 013a/031a 0145/0415 0146/0416 0147/0417 0148/0418 0149/0419 014a/041a 0156/0516 0157/0517 0158/0518 0159/0519 015a/0a15 0167/0716 0168/0618 0169/0916 016a/061a 0179/0917 017a/0a17 018a/0a18 0246/0246 0247/0247 0248/0248 0249/0924 0257/0257 0258/0258 0259/0925 0268/0268 0269/0269 0369/0639
```
The baseline table is much smaller than the register: for example the eight-name certificate has ten translation orbit representatives for seventy quartets. The pair load vectors by undirected cyclic distance are (4,3,3), (5,5,5,5), (7,7,7,7), (10,9,9,9,10), (12,12,12,12,12), (15,15,15,15,15). For replay: normalize each quartet as a sorted set and each matching as a sorted set of sorted pairs. On generating all translates check that repeated quartets carry identical matchings, the number of quartets equals binom(n,4), and the pair load vector agrees. In particular eight names correct **nine separately wrong scalars** or **nineteen separate scalar erasures** on the full bank (or mixed 2t+e≤19). This is distinct from the 14-quartet punctured bank for one wrong *whole report*.

This balances loads on the modular cyclic distance classes, not edge orbits under every projective symmetry. The exact expression D+min b_e holds for all n≥7, but existence of a balanced assignment in every dimension is not asserted here. No extension to cross-prime arithmetic gluing is made.
