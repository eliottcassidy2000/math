# Angular support through any depth is an exact weighted lift

Continue the [order-p supported seam](https://github.com/eliottcassidy2000/math/blob/6aab287230dac60997f7d25727eef57e201fa9b7/research/scalar-angular-order-p-supported-seam.md) for the **row-weighted** angular matrix X_B, where rows are character marks. Let B=∏ C_(p^a_i), Q=B/p^h B, and write p^N=|B|, p^M=|Q|. Let E_h be the output submodule on character marks of order at most p^h; it is naturally identified with the full output lattice of X_Q. For a nonzero cyclic mark v of Q let d(v) be its order exponent and e_min(v) the least order exponent of any lift of its generator. Then under that identification the exact supported image is
```
im(X_B) ∩ E_h = X_Q diag_v(p^(N−M + d(v)−e_min(v))) Z_p^marks(Q).
```
The higher output rows are required to be zero **integrally**, not only after reduction. For h=1 this gives the original formula. For a balanced rank-r group of depth b, e_min(v)=d(v)+b−h, so the whole supported image is **p^((r−1)(b−h)) im(X_Q)**. In rank two the complete supported Smith list is thus the balanced depth-h three-band list with b−h added to every exponent. This does not hold for the transpose convention in general.

## Why the precise weights appear

Choose generators of lifted marks compatibly with the quotient generators (or account for the same Teichmüller units). Embed the quotient character outputs by zero outside E_h, denoting the embedding by I. By [reciprocal angular duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), X_B^(-1) is p^(1−N) times the reciprocal row-weighted matrix Y_B. At a full mark projecting to v, a lift of order p^e gives the v-row of Y_Q multiplied by p^(e−d(v)). Thus the coefficient at that mark in X_B^(-1) I X_Q z equals
```
p^(e−d(v)−(N−M)) z_v,
```
and it is zero at marks projecting to zero. Here Y_Q X_Q=p^(M−1) Id. Integrality for every lift is precisely the condition stated in the theorem. In coordinates, e_min(v)=max_(i:v_i≠0)(a_i−ord_p(v_i)), using the nonzero coordinate representative in its quotient cyclic factor; lift every zero coordinate by zero. The exponent N−M+d−e_min is nonnegative because the kernel of a lifted cyclic mark's projection fits inside the full quotient kernel.

There is a counting interpretation of the rational map X_B^(-1) I X_Q. A cyclic mark of order p^e over v has exactly p^(e−d) generators over its specified quotient generator: all such preimages are generators. The total number of element lifts is p^(N−M). So this rational lift is a **weighted average of cyclic marks**, with weights equal to the number of element lifts represented by that mark. Pushing back down on mark columns sums these weights to one. In the balanced case every fiber is uniform and the minimal denominator agrees with the independently proved [equivariant section price](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7290c2ef5ff209cf5bcd317d2b010b2fefa555d2/notes/scalar-angular-quotient-equivariant-lift-price.md). In a mixed-depth group it need not be a plain average.

## A nine-element fiber with five cyclic marks

For B=C₈₁×C₉, h=2, consider the quotient generator (0,3) in C₉². Its nine element lifts are (9k,3), 0≤k<9. Three have order 3, giving three marks with one representative each; six have order 9, giving two marks with three representatives each. The five lift weights are therefore (1,1,1,3,3)/9. The shortest representatives force two digits in this direction; a primitive long-axis quotient mark has no extra supported-image digit because every lift already has order 81. This keeps the difference between the quotient Smith factors and the integral higher-row support constraint explicit.

This is a scalar angular comparison and does not reconstruct a named projective Lean map.
