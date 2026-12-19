# Complex zeros measure the endpoint repair in the local period statistic

For a local affine return with a nonzero, integrally solvable near-identity defect of rank b, the inverse-period normalizer is the entire function
```
Z_k(γ)=E[P_k^(−γ)].
```
In the [critical window](./absolute-shtuka-affine-orbit-critical-window.md) its complex zeros near γ=b form a rescaled lattice. The **same endpoint constants** measured on the real axis determine the first two displacements of this lattice. This is a finite orbit partition function, not an arithmetic L-function.

Set a=k(γ−b)log p, z=a/k and normalize by u^γ p^[γ(s+k)], as in the [endpoint theorem](./absolute-shtuka-critical-window-endpoint-corrections.md). Write F_k(a) for that normalized normalizer, and A=C(1−p^(−b)). Euler's [all-order discrete decomposition](./absolute-shtuka-critical-window-all-order-boundary-expansion.md) has a particularly simple holomorphic form for the constant test f=1:
```
F_k(a)= A (e^a−1)/(e^z−1) + L(z) + e^a R(z) + O(k p^(−k)),
```
locally uniformly for complex a in a fixed compact set. At a=0 the quotient is interpreted by continuity. Here L(z)=Σ_(w<w_0) g_w e^(zw) is the initial-shell polynomial, and
```
R(z)= Σ_(n|N) L_period(n) (u p^s/n)^(b+z/log p)
    + Σ_I β_I(b+z/log p) C_I (1−p^−(b−r_I)) / (p^r_I e^z−1).
```
The last sum is over full-rank missing tame sets with 0<r_I=d_I<b. Use real logarithms for positive bases in all complex powers. These are finite holomorphic expressions near z=0. The estimate follows directly from the discrete decomposition: for bounded complex a the absolute weights in individual geometric tails are bounded by the corresponding real geometric bounds times exp(O(|a|)); extending the short-end sums to infinity costs O(p^(−k)). Dropped deficient-rank blocks and deep Smith errors retain the same exponential estimates. Thus no analytic continuation of an infinite-period zeta function is required.

## Locate the zeros, including the first horizontal drift

Define near z=0
```
H(z)=[A−(e^z−1)L(z)]/[A+(e^z−1)R(z)],    h(z)=log H(z), h(0)=0.
```
For any fixed nonzero integer j let a_j=2πij. For sufficiently large k, F_k has exactly one zero in a fixed small disk about a_j. Its coordinate differs by O(p^(−k)) from the analytic solution of
```
a = a_j + h(a/k).
```
Indeed multiplying F_k by e^z−1 and dividing by the nonzero denominator above gives e^a−H(a/k)+O(p^(−k)) on the disk. The implicit function theorem gives the nearby simple model zero; its derivative tends to one. Rouché on a small fixed circle gives uniqueness, and on a circle of radius C p^(−k) around the model zero gives the stated estimate. Away from those disks and a=0 there are no zeros on any fixed compact set for large k, since F_k/k tends uniformly to A(e^a−1)/a. That limit is nonzero at a=0, so the extra zero introduced there by multiplication is not a normalizer zero.

Writing h(z)=h_1 z+h_2 z²+O(z³), the corresponding zero of the original normalizer is
```
γ_j=b+[a_j/k + h_1 a_j/k² + (h_1²a_j+h_2a_j²)/k³]/log p + O(k^(−4)).
```
In particular h_1=−(L(0)+R(0))/A encodes the real-axis boundary constant in the *imaginary separation* of the complex zeros. All coefficients are real in h, so the first possible horizontal drift is −h_2(2πj)^2/(k³ log p), where
```
h_2=−[L'(0)+R'(0)+(L(0)+R(0))/2]/A
    +(R(0)^2−L(0)^2)/(2A²).
```
Higher coefficients are similarly determined by the single analytic equation, not by a new expansion of the interior bulk.

For T(x)=(1+p)x at odd p, A=p−1, L(z)=−(p−1), R(z)=p. Thus H(z)=(p−1)e^z/(p e^z−1), h_1=−1/(p−1), and h_2=p/[2(p−1)^2]. The first horizontal drift is strictly towards Re(γ)<1. This example has an exact finite geometric normalizer, so the model zero equation has no remainder.

## Archive connections

- [Sector estimates for the synthetic rare-doubling defect](./gilbreath-rare-doubling-defect-sector-and-derivatives.md) similarly require control on a complex neighborhood rather than a real-axis sign check. The partition function here, however, is a finite exact sum.
- [Marked observer moves](../05-knowledge/results/marked_observer_moves_collatz_27_20261208.md) compares two completions before quotienting. The independent long- and short-period Smith costs here enter separately in a quotient H, even though the first-order displacement sees just their sum.
- [Laurent dihedral-fiber ranks](./exponential-integral-laurent-dihedral-fiber-rank.md) distinguishes rotation from reflection using the same marked endpoint. Here the imaginary spacing and real drift likewise read different endpoint data.
