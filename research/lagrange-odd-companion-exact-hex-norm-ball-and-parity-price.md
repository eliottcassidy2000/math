# Exact translation balls and parity price for odd companion clocks

[Parmenides' volume law](https://github.com/eliottcassidy2000/abstract-structures/blob/8df31cc7d80e164e8c5166a9eba0b43a4c625c78/abstract-concepts/gilbreath-two-short-gap-persistence-and-odd-clock-volume.md) identifies the projected cross-polytope of the odd clock. Its translation-ball census admits a direct integer formula, and the same canonical representative gives the exact cost in a-letters when the dihedral parity is specified. This is independent of the extra b-letters needed to visit the available heights.

## The exact projected ball polynomial

Write ℓ=2k+1, A=Z^ℓ/Z·1, and g(v)=min_t Σ|c_i+t|. Each class has a unique representative with median zero. Let a and b be its numbers of strictly positive and strictly negative entries. The median condition is exactly a,b≤k. For an integer R≥0,
```
 |{v:g(v)≤R}| =
 Σ_(0≤a,b≤k) [ℓ!/(a! b! (ℓ−a−b)!)] · binom(R,a+b).
```
Choose the two sets of signed positions, then positive magnitudes with total at most R; their count is the displayed binomial, including the empty support. Thus the whole Ehrhart polynomial is explicit in the binomial basis. For ℓ=3 this is 1+6R+6 binom(R,2)=3R²+3R+1. The leading coefficient in all dimensions is ℓ/(k!)² from the term a=b=k. The next coefficient is exactly half the dimension times the leading coefficient: kℓ/(k!)². Indeed the rank-2k term supplies the negative correction −k(2k−1)ℓ/(k!)², while the two rank-(2k−1) terms supply +2k²ℓ/(k!)². Multiplying this lattice census by 2R+1 and by the 2ℓ possible phases gives the exact outer-box census, not an assertion that all those points lie in the actual Cayley ball of that radius.

## Exact a-letter count with the other rail specified

Let d be the desired signed dihedral translation. If g(v) and d have the same parity, its least admissible count on the reduced shore is g(v). Otherwise it is
```
  g(v) + ℓ − 2 max(a,b).
```
Indeed a lift of v is c+t·1, and since ℓ is odd its signed mass parity changes exactly when t is odd. Every expression in signed projected steps has a count congruent to its lift's mass modulo two, no less than that mass. The ℓ₁ objective is discrete convex; among odd t the minimum is reached at t=+1 or −1. Those displacements cost respectively ℓ−2b and ℓ−2a, as is seen by counting negative and positive entries in the median-zero vector.

The exact least a-count compatible with both rails, allowing all 2ℓ height types, is the maximum of |d| and this parity-corrected cost. The two numbers already have the same parity. Choose a shortest signed expression for the corrected lift, add canceling signed pairs if needed, then choose the dihedral signs to sum to d. Odd ℓ gives each projected direction with both dihedral signs in a full phase circuit. Conversely no assignment can beat either bound. The parity premium ranges from 1 up to ℓ; at v=0 an odd d really requires at least ℓ marks when |d|≤ℓ. Thus a pure parity mismatch need not cost one mark, and the zero reduced vector is a sharp hostile case.

This is an exact [named digit/width separation](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md): the two sign counts, not the norm alone, control the hidden carry. The full ordinary word metric still needs the cost of traversing the chosen heights; the formulas here do not solve that optimization or yield a finite-table halting reduction.
