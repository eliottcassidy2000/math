# Ternary second-wheel mixing never holds on an incomplete block

Extend the [exact complete-block rule](https://github.com/eliottcassidy2000/math/blob/7b5e7225e3a9010c3b205624815a29789ee98eb3/research/hardy-ternary-histogram-second-wheel-exact-obstruction.md). Let the radix be b≡1 mod 3, and fix the histogram of the upper word (leading zeros permitted), and optionally a lower suffix. The three lifts above its fixed residue modulo b−1 have a complete length-dependent classification. Truncation by two sites prevents exact balance; truncation by one balances only in a missing-color case. This is a count for integers, not actual prime pairs.

Use variables x,y,z for the color counts and write L_i=x+ω^i y+ω^(2i) z, ω³=1, ω≠1. The first Fourier coefficient is a coefficient of (x³+y³+z³−3xyz)^R times 1, L_0 or L_0 L_1 according as length is 3R, 3R+1, or 3R+2. The lower suffix only shifts and permutes phases. The complete-block case is the cited theorem. A coefficient of the norm power with congruent input counts has a nonzero leading term given by their common least residue j, and every further term is more divisible by 3, as in that proof.

At length 3R+1, two counts have the same residue and the singleton is one greater mod 3. Only the singleton variable in L_0 can produce a nonzero coefficient of the remaining norm power. If the singleton count is zero, this term is not available. **This gives a boundary exception:** at length 3R+1 the three lifts balance exactly when the singleton color is absent. For example color counts (0,2,2) in four slots split 2,2,2. If the singleton is present, the single term survives.

At length 3R+2, relabel colors so x is the singleton. Relabeling colors amounts to an affine permutation of F_3 and does not affect Fourier vanishing. In L_0L_1 only the monomials x² and yz can contribute, with opposite coefficients +1 and −1. Write the counts in one of the following forms:
```
raw counts                   least-residue contributions, after subtraction
(3A+2,3B,3C)                x²: j=0; yz: j=2 (if B,C>0)
(3A,3B+1,3C+1)              x²: j=1 (if A>0); yz: j=0
(3A+1,3B+2,3C+2)            x²: j=2 (if A>0); yz: j=1
```
In the first case, relative to the leading x² norm contribution, the leading yz norm contribution is 9BC/2. In the other two the leading x² contribution divided by that of yz is −3A and −3A/2 respectively. These ratios have strictly positive 3-adic valuation when the numerator term exists. The low-valuation term is always present, higher terms cannot cancel it, and balance is impossible.

Correct combined statement: for length 0 mod 3 use the complete-block condition; for length 1 mod 3 use the absent-singleton condition; for length 2 mod 3 exact equal counts never occur.
