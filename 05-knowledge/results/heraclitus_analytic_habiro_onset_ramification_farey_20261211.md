# The ramification cost of an optimal finite Habiro onset is a Farey problem

Extends [Lagrange's exact onset staircase](https://github.com/eliottcassidy2000/math/commit/77221a1db79f4f30a7577721470795605c6a73d3). The [finite forward score](https://github.com/eliottcassidy2000/math/commit/89f1955f45041753419ca15b78dca252853dcc71) and the [mixed-characteristic horizon cap](https://github.com/eliottcassidy2000/math/commit/85eff5ecac8730ea603be4b62e332c519f97b6a0) optimize different quantities. Here the objective is the **smallest ramification index in equal characteristic** among finite extensions of ℱ_p((u)) attaining the unrestricted best sustained onset. The old [Pell approximation draw](https://github.com/eliottcassidy2000/math/commit/81180d18adfb095ab3ef81e4878cbca720d27804) suggests evaluating a discrete threshold by a determinant-one neighbor rather than by a real infimum.

Let ε be the smallest inverse parameter and (k\ge1) the forward power. Set (c=1-1/p), (L(n)=\sum_{j=1}^n p^{v_p(j)}), and let (N_*) be the unrestricted optimal onset from Lagrange. If (N_*=1), put μ=1. Otherwise write (N_*=aB) with (B=p^J), (1\le a<p), and put
```
mu = c J + (a B + c J) / ((a+1)B-1).
```
The **minimum ramification index** is the smallest positive denominator of a reduced rational in the open interval
```
(k/mu, epsilon).
```
In particular a fixed ramification cap (E) attains the unrestricted optimum exactly when its strict Farey predecessor of ε (allowing positive numerators and denominators at most (E)) is greater than (k/\mu). No bound with strict endpoint replaced by a weak one is valid.

## Why this is the next breakpoint

The digit formula in the staircase note says each base-(p) digit (d_jp^j) contributes (d_jp^j(1+cj)) to (L). In the block (aB\le n\le(a+1)B-1), the top digit is fixed. The lower digits carried by the right endpoint have smaller individual ratio (1+cj\le cJ+1/p), while the endpoint ratio itself is the displayed μ, greater than (cJ+1/p) (if (J=0) there are no lower digits). Removing any lower digit can only raise the ratio. Within one (J), these block minima increase with (a) (or are equal for (J=0)); across exponents the last block's ratio is at most (cJ+1), whereas the next first block's ratio is greater than (c(J+1)+1/2\ge cJ+1). Thus μ is exactly the minimum of (L(n)/n) over (n\ge N_*), attained at the end of the first available block.

Lagrange's residue-order reduction gives (\delta=s/(rE)) where (s) is the integral valuation of (1-q^r), (E) the ramification index over ℱ_p((u)), and (r) the residue order. If the last bad integer (n_*=N_*-1) is positive, (r>1) delays onset past (r n_*), so it cannot realize (N_*). If (N_*=1), a positive forward score at index 1 likewise requires (r=1). With residue order one, the sustained forward test at (N_*) is exactly (\delta\mu>k), while the inverse list is exactly (\delta<\varepsilon). Every positive rational (s/E) is realized at that ramification by (u=t^E,q=1+t^s). Reduction of the fraction makes its denominator the least possible index. This proves both claims.

## A finite fixed onset can require arbitrarily high ramification

Let ε decrease toward a breakpoint ε_c=(k/\mu=A/Q) from above, with (A/Q) reduced, so (N_*) is fixed on that side of the jump. Set Δ=ε−ε_c. If (s/E\in(\varepsilon_c,\varepsilon)), then (Qs-AE\ge1), hence (E>1/(Q\Delta)). Conversely choose the smallest (E>1/(Q\Delta)) in the residue class (AE\equiv-1\pmod Q) and set (s=(AE+1)/Q). Thus
```
1/(Q Delta) < E_min ≤ 1/(Q Delta) + Q.
```
For sufficiently small Δ (e.g. Δ<1/Q²), the determinant-one construction is itself exactly optimal, since determinant at least two requires a strictly larger denominator.

Example: (p=2,k=1,\varepsilon=3/4+1/1000) gives (N_*=2) and μ=4/3. The optimum requires index **251**, realized with (s=188), since (E>250) and the first determinant-one denominator is (E\equiv1\pmod4). Determinant at least two would require (E>500). This is a sharp cost of finite approximation, not a classical analytic point for the complete convergence conditions or a decision about the Tate line.
