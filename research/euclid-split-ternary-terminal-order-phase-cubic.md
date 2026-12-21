# Phase-resolved cubic for the split ternary terminal order

[Shannon's terminal-order calculation](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) gives monotonicity and the leading term T³/72. The six-phase factor table gives the entire phase polynomial and an exponentially small remainder.

Write T=6(b−3)+2+r, 0≤r≤5, and take b≥4. Put P_i=∏_{j=1}^i(1−2^(−j)), L=log₂P_∞. For the rectangular factor F_i and the completed square S_i, the group orders give
```
log₂|F_i| = 3i²+3i+1 + log₂ P_i + log₂ P_(i+1),
log₂|S_i| = 3i²+1 + 2 log₂ P_i.
```
Here the tensor translations contribute i(i+1) or i², and the square's flip contributes one. The swap of two complete rectangles has order 2|F_i|².

The base bank `J × ∏_{i=3}^{b−1}(W_i×F_i)` has logarithmic order
```
3b³ + (1+6L)b + K + O(2^(-b)),
K = log₂|J| − 84 − 18L
    + 3Σ_{i≥3}(log₂ P_i + log₂ P_(i+1) − 2L).
```
Indeed each old bank contributes 9i²+9i+4 plus the product correction, and those quadratic polynomials sum exactly to 3b³+b−84. The infinite correction converges geometrically, since log₂ P_i−L=O(2^(−i)).

To obtain the full terminal log-order add Q_r(b)+m_r L to the base expression, with the same exponentially small remainder:
    
| r | Q_r(b) | m_r |
|---|---|---|
| 0 | 3b²+3b+1 | 2 |
| 1 | 6b²+3b+2 | 4 |
| 2 | 6b²+6b+3 | 4 |
| 3 | 9b²+6b+4 | 6 |
| 4 | 9b²+9b+4 | 6 |
| 5 | 12b²+15b+8 | 8 |

These are obtained by the exact six terminal products, not a fit to numerical orders. In particular the two heights that collide in completion time (r=3,4 in one cycle) have the exact order ratio |F_b|/|S_b| between the larger and smaller seed heights:
```
|F_b|/|S_b| = 2^(3b)(1−2^(−b−1)).
```
So although their stopping times agree, the terminal order separates them by an exponential factor in b. The order is a quantitatively stronger record of the height than the stopping rung.
