# Shared noisy schedules have a collective drift law

Combine the [common-clock integrality criterion](https://github.com/eliottcassidy2000/math/commit/990212d46027b51ce30cef87ffe11b1b543702), the [single-motif drift law](https://github.com/eliottcassidy2000/math/commit/367b3370e63d15d2da9c803c3afefc617fb74538), and the [shared-query price transfer](https://github.com/eliottcassidy2000/math/commit/4db82f7f96c95ab24d265f2cd4e3317273575310). The noisy multicover excess for a shared family is governed by the **common roots with their common multiplicities**, even when individual motifs have noncyclotomic circle roots.

Fix binary motifs B_i, all with demand m, and put h=min B_i(1). Among the active motifs of size h take D to be their common cyclotomic factor with multiplicities, and assume that every common unit-circle root is a root of unity. Write E_i=B_i/D for active i and g=h/D(1). Let D_k truncate the multiplicities of D at k. Then, for the optimal shared mark density minus m/h:
```
g ∤ m:                        Θ(1);
g | m and j>0:                Θ(m^(-1/j));
j=0:                          eventually exactly 0,
j=min{k≥1 : h divides m·D_k(1)}−1 .
```
Constants depend on the fixed family and the asymptotics are along the indicated residues.

**One common integral register.** The E_i have no common circle root. With reciprocal conjugate on the circle denoted by *, set W=Σ_i E_i E_i* and K_i=E_i*/W. These are Laurent-rational functions analytic in an annulus around the circle: W is strictly positive on the circle. Thus the coefficients of K_i decay exponentially and Σ_i K_i E_i=1. For any shared schedule x with active slacks s_i=B_i*x−m≥0, the exact identity is
```
D*x−m/g = Σ_i K_i*s_i.
```
The left side is an integer register shifted by m/g. Averaging absolute values bounds its mean by a constant times the common mean slack h·density−m. This forces the constant gap on nondivisible levels. In a window where **all** active slacks vanish, truncate x to that window (the raw marks there are ≤m). The same inversion bounds the integer shifted register by O(m exp(−c·distance)) away from the ends. For g | m it therefore vanishes exactly after trimming O(log m). The remaining window obeys the exact D recurrence at demand m/g; the minimum-degree argument bounds its length by O(m^(1/j)) when j>0. Every long schedule pays a unit of at least one active slack every O(m^(1/j)) positions; averaging across finitely many active motifs gives the lower bound.

**A common positive seam.** Invert D_(j+1) on a period N≡1 mod the common root period. Each active quotient B_i/D_(j+1) is strictly positive on the nonnegative real axis and has positive endpoint coefficients. One fixed polynomial Q=(a+z)^t, with a chosen so Q(1) is coprime to D_(j+1)(1) and t large enough for all quotients, makes all the seam images B_i Q/D_(j+1) coefficientwise nonnegative. The sum congruence gives an integral inverse as before, and the shared lift has deviation O(N^j) around m/h. Choosing a sufficiently small coefficient in N≍m^(1/j) gives positivity **and** enough slack for every larger motif: its average margin is a positive constant times m, whereas the entire convolution deviation can be kept below half that margin. This gives the matching upper. In the zero-drift case the eventual exact shared cover was already given by the distinct-factor criterion.

This is a theorem about sampling schedules and, where the shared two-contact query reduction applies, its coefficients. It does not use actual prime-contact sparsity.
