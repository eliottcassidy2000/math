# The exact backward reset clock enlarges the Rule 30 linear-time window

Use the [adaptive fresh-bit construction](https://github.com/eliottcassidy2000/math/commit/4fa21a7e149e4f4a8d8daa67f54a337f8621d750), but read successive bits until the full subset of four incoming pair states merges, rather than testing only disjoint four-bit words. The phase durations are independent copies of a positive integer random variable τ with probability generating function
```
G(x) = E[x^τ] = x^4 / [8(1−x/2)(1−x/2−x^3/4)].
```
In particular Eτ=10. Let τ_1,…,τ_t be independent. The new inclusion bound for the fixed-zero-wall strip is
```
0 ≤ |im(F_w^t)|/2^w − 2^(−t) ≤ Pr(τ_1+⋯+τ_t > w−t).
```
The same probability upper-bounds the exceptional set where different inverse branches can give different wall traces. For every fixed α<1/11 that set tends to zero exponentially when t≤αw. For t≤23w/500 the image density is 2^(−t) with exponentially small **relative** error.

**Clock calculation.** Use A,B,C,D for the elementary states and X,Y,Z,W for pair subsets as in the image-clock note. With s=x/2, generating functions g for remaining reset times obey g_Z=x, g_W=xg_X, g_Y=s(g_Z+g_W), g_X=s(g_X+g_Y). The three-element subset ACD has the same two exits as X, while ABC stays on label 1 and otherwise goes to ACD. The full subset has exits ACD and ABC. Therefore G=s g_X/(1−s), which simplifies to the formula.

**Exposing the times.** During inverse phase j, each read bit at spatial column i is the fresh target bit i+j XOR a function of already consumed later target bits. So the new subset labels are independent fair bits up to the reset, even when the reset times are stopping times. Upon stopping, all branches have recovered the same prefix on the left and the new phase's first spatial index is two less than the last used at the preceding phase. The top-row cursor, however, moves left by just one, so no top bits are discarded. Budget w−t top positions suffices to avoid reading outside the positive columns. The chance we exhaust the budget before t resets is bounded by the displayed tail. A fixed inverse branch still has probability exactly 2^(−t) of passing all left walls.

For absolute synchronization, G is analytic past x=1 and has mean 10, so for α<1/11 a small exponential tilt bounds the tail exponentially. For relative error use x=11/10 and divide the Chernoff bound by 2^(−t), yielding x^(−w)(2xG(x))^t. Here 2xG(x)=161051/21105; the integer inequality 161051^23·10^500 < 21105^23·11^500 proves exponential relative accuracy at t≤23w/500. The constant is sufficient, not claimed sharp.
