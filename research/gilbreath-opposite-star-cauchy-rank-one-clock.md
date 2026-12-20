# The binomial path clock moves its Cauchy kernel in one direction at a time

[Hadamard's Cauchy ensemble](https://github.com/eliottcassidy2000/math/blob/4aedcb10ddd376dc958e1ccf4a97e0e4093da5d8/research/hadamard-opposite-star-uniform-path-cauchy-parity-law.md) samples a uniform shortest path at an independent Bin(N,p) time. The inclusion kernel for the length bits has **rank-one derivative at every bias**. At the fair bias its derivative lives entirely on lengths of the **same parity as the side m**. Thus the two marginal registers may both be independent fair coins at the center, yet only one carries any first-order response to clock bias.

Use t=log(p/(1−p)), A=diag(1,…,m), and the Cauchy matrix `C_ij=1/(i+j)`. Put v_i(t)=e^(it/2)√(2i d_i), where i is the row index and d_i is Hadamard's positive multiplier. Then `L_t=diag(v(t)) C diag(v(t))` and `K_t=L_t(I+L_t)^(-1)`. Entrywise differentiation gives
```
L'_t = (A L_t+L_t A)/2 = v(t) v(t)^T/2,
K'_t = w(t) w(t)^T/2,     w(t)=(I+L_t)^(-1)v(t).
```
In particular the entire kernel is increasing in positive semidefinite order as the bias advances, even though the natural path does not increase its set of row lengths (a row can lengthen). The derivative of the i-th inclusion probability is w_i²/2.

## Identify the moving parity sheet

At t=0, J=diag((-1)^i) and Hadamard's inverse formula says `J L_0 J=L_0^(-1)`. The Cauchy system `C r=1` has
`r_i=prod_j(i+j)/prod_(j≠i)(i−j)=(-1)^(m−i)2i d_i`.
For a direct verification, evaluate the partial fraction expansion of `1−prod_j(z−j)/(z+j)` at z=1,…,m; its residue at z=−i is precisely r_i. It follows that `L_0^(-1)v(0)=(-1)^m J v(0)`, and hence `Jw(0)=(-1)^m w(0)`. Thus every length of opposite parity has derivative exactly zero at the fair clock, while the whole derivative is nonzero.

For the natural full distance D=sum i X_i, the tilted law weights each shape by exp(tD); consequently `Cov_t(X_i,D)=w_i²/2`. Since the clock makes D binomial, the exact budget is
```
sum_i i w_i(t)^2 = 2 N p(1−p).
```
Also the complement identity `K_{−t}=I−J K_t J` makes each centered inclusion probability odd in t. Therefore the lengths of the inactive parity have deviation O(t³) around the fair clock (for each fixed chart). At side m=1 only the odd register exists; at side m=2 the only moving first-order bit is length 2 with derivative 3/8 in t, reconciling the binomial variance 3/4.

This is a differential analogue of the [marked dyadic staircase test](https://github.com/eliottcassidy2000/math/blob/cc869a1404141e1b94e5db8d5dc834350077b9f8/research/gilbreath-opposite-star-joint-parity-dyadic-cutoff.md) and the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the mark is not obsolete even when both marginal registers agree at one clock value. This is uniform-path sampling at binomial time, not uniform interval states or prime adjacency.
