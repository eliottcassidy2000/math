# The quartic tournament can forget the rational halving line even with all counts

For q≡5 mod 8 and a split cubic with full rational 4-torsion, the fourth-power marks form a **directed tournament**: for each nonzero square difference exactly one sign is a fourth power. The [quartic marked-root read](https://github.com/eliottcassidy2000/math/blob/916b86a2fe4374ec0ae2b3f6df8ddf4eb191b92f/research/nemenyi-paley-quartic-triangle-named-frobenius-mod-eight.md) has a new ambiguity in this lane. The tournament and the exact point counts over every extension may still miss which named root line has a rational order-eight lift.

For ordered roots a,b,c write ε_ij=0 when i−j is a fourth power, else 1. In the marked root basis Frobenius mod 8 is I+4A with
```
A = [[d,u],[v,d+1]],
u = ε_ba+ε_bc,    v = ε_ab+ε_ac.
```
The off-diagonal proof is the same halving sign calculation as in the q≡1 mod 8 lane. The trace is one because det(Frob)≡q≡5 mod 8. Now det A=uv, independent of d, so the point-count bit #E/16 mod 2 is already forced by the edges and cannot supply d. One additional local mark suffices: take r²=a−b and s²=a−c and set d=0 if r(r+s) is square, 1 otherwise. This is the sign at root b of the half of a rational half Q_a of T_a; by the [explicit halving sign translation](https://arxiv.org/pdf/1702.02255#page=4), it reads the T_a coefficient. The sign is independent of choices of r and s because (r+s)(r−s)=c−b is square and −1 is square.

## A same-count, different-j witness over F₆₁

For the Legendre curves E_λ:y²=x(x−1)(x−λ), use ordered roots 0,1,λ. The following entries are exact:
```
λ   j   #E    ε_01 ε_1λ ε_λ0   r   s    r(r+s)   A
15  32  64     1    0    0     50  31      24    diag(1,0)
42  56  64     1    0    0     50  43      14    diag(0,1)
```
Here 24 is nonsquare and 14 square modulo 61. The counts follow by summing the cubic quadratic character; the j-values use the usual Legendre formula. Equal counts at the base give equal counts in every extension by the common Frobenius polynomial. The different j-values also rule out an underlying geometric isomorphism. At λ=15 the kernel of A is the line of (1,0) as an elliptic point; at λ=42 it is the line of (0,0). These are opposite named directions in the same ordered tournament. The two matrices are conjugate after dropping the names, so this is a **marked-line** obstruction, not a difference of abstract 2-primary group factors.

There is a smaller named alias at q=13 with λ=4,10, the same cyclic quartic tournament and count 16, but those curves are isomorphic after a root permutation; the F₆₁ example avoids that explanation. This is finite-field Frobenius bookkeeping, not a BSD rank conclusion.
