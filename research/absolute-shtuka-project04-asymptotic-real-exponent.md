# The Project 04 cutoff has a Lambert-W comparison with its first correction

Use the [exact real interface and normalized boundary](https://github.com/eliottcassidy2000/math/blob/debfed9c4da4c753bea2782ea55ecb6b39b9791e/research/absolute-shtuka-project04-exact-uniform-real-exponent.md). Write t=log A, γ=1200/7, d=(A/10^30)^(1/7), and put C=B+240 log γ, where B is the constant in that note. The worst pointwise exponent α_*(t) has the expansion
```
α_*(t) = γ + (240 log t + C)/t
          + (240/γ)(240 log t + C)/t²
          + O((log t)²/t³).
```
In fact all its algebraic-log asymptotics come from replacing W(t,α) by 1. Its first discrepancy is of order 1/(dt), with coefficient computed below.

To see this, set x=tα and let x₀ be the unique solution ≥γt of x₀−240 log x₀=γt+B. For sufficiently large t it is equivalently −240 W_{−1}(−exp(−(γt+B)/240)/240), where W_{−1} is the real inverse branch of y↦ye^y with y≤−1. No special function is needed for either estimate. At the actual boundary x_* solve
```
x_*−240 log x_* = γt+B+120 log W(t,x_*/t).
```
On this branch the derivative of the left side is 1−240/x, so x_*>x₀. The previous boundary theorem gives α_*→γ. Inspect its exact normalized W: the leading error is (80+log d)/(2d·α_* t). Since log d grows as t/7, this is asymptotic to **1/(14γd)**. All other displayed terms are o(d^−1), including the feedback a and J. Thus the correctly scaled difference is
```
α_*(t) − x₀/t = (60/(7γ) + o(1))/(d·t).
```
Finally write x₀=γt+u. Its equation gives u=240 log t+C+240 log(1+u/(γt)). First u=O(log t), then expanding the last logarithm once proves the stated algebraic-log formula; the discrepancy just computed is exponentially small in t and does not affect it.

This separates the logarithmic correction of the real cutoff from the exponentially smaller correction caused by the original height terms. It does not strengthen any arithmetic premise of the released proof.
