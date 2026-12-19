# A base-one proof of the simultaneous deep-split and center-bank obstruction

[Shannon's simultaneous obstruction](https://github.com/eliottcassidy2000/math/blob/4257bed62bfb79d3e5d14d51cad57e47ca707c4e/research/shannon-pollock-dyadic-deep-split-bank-no-exception.md) keeps any desired split-prime divisibility in the initial norm while defeating any finite bank of replacement-center primes for both solid laws in the 1:3 quartet chart. His base-four construction removes two additional candidate centers using inert tests at 17 and 11. **The same theorem has a base-one construction using only the norm-integrality check at 3 for replacement centers.**

Let S be the finite bank and M any product of split-prime powers. Use dyadic a≡1 mod 27, mod M, and mod each p≥5 in S. This holds for arbitrarily large a=2^j with j a multiple of the relevant orders. Use an even negative wall-distance s≡1 mod 3, let r=12−9s and C=r²+3s², and use the norm Q=(a−r)²+3(3a−s)²=28a²−24a+C. As in [the corner argument](https://github.com/eliottcassidy2000/math/blob/fd417a6530f310697bc56d73ff1078a9e011d51a/research/pollock-any-fixed-smooth-center-bank-both-solids.md), no positive quartet at a has this norm for a sufficiently large relative to the fixed intercept C>144. All possible repaired centers are in (a,2a), by the same two height comparisons.

For each power p^e in M, split the norm as (a−12+9s±u(3a−s)), where u²=−3 mod p^e. One linear factor in s has unit slope because the two slopes sum to 18. Choose s to make that factor vanish. The target factors now satisfy
```
F_T = 7a² + 3Q/4 − 1 ≡ 6 mod p,
F_O = 28a² + 3Q + 2 ≡ 30 mod p.
```
Both are units at every split p, since p≡1 mod 3 and p≥7. For p≥5 in S but not M, instead choose s avoiding the roots of both target polynomials with a=1. There are at most four roots in total (the quadratic coefficients vanish at 7 but the linear coefficients do not). CRT imposes all these choices and the two small-prime restrictions on s, then leaves infinitely many negative s. Fix just one such s for the dyadic family.

The scaled targets are H_T=4aF_T and H_O=4aF_O. We have C/4=21s²−54s+36, so a≡1 mod 27 gives F_T≡9(1+s²)≡18 mod 27. Also F_O≡6 mod 9. Thus the only possible odd prime from S is 3, with exponent at most two for tetrahedra and one for octahedra. Each replacement b must divide H, so in (a,2a) the only choices are **3a/2** (either law) and **9a/8** (tetrahedra only).

* For 3a/2 the required norms are (35a²−144a+6C+4)/9 and (35a²−144a+6C−2)/9. As C≡0 mod 3 and a≡1 mod 9, the numerators are 3 and 6 mod 9, respectively.
* For 9a/8 the tetrahedral norm obeys 3Q'/4=8F_T/9−7b²+1. Here 3|b and F_T/9≡2 mod 3, so the right side is 2 mod 3. Thus Q'/4 cannot be an integer and there is no same-parity norm.

There are no inert auxiliary primes. In particular the slope test and split-depth requirements do not have to leave room for an extra local test at 11 or 17. The theorem still concerns the fixed chart and a finite support bank, not all choices of centers.
