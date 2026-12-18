# Logarithmic shell law for primorial phase counts

The [second count coefficient](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-primorial-signed-entrance-window-second-count.md) implies a joint distribution statement at the *top* of the allowed drift range. Fix the primorial support of size k≥2, a mask and one activated sign in its entrance window. Put a_i=log p_i, W=product a_i, T=log X. For any fixed λ>1, the number of phases whose least drift lies in (X/λ,X] is
```
(log λ) T^(k−1)/((k−1)! W) + o(T^(k−1)).
```
In particular, conditional on this shell the drift ratio h_min/X is log-uniform on [1/λ,1], not uniform in physical height. Every activated sign has the same leading shell count despite potentially different multipliers 30 and 90. This follows by subtracting the two second-order expansions at T and T−log λ; the second-coefficient contribution cancels at this order.

There is also a joint limit which does not forget the prime exponents. If b=product p_i^e_i, the proportions u_i=a_i e_i/T converge in this shell to the uniform law on the simplex Σu_i=1, u_i≥0 (Dirichlet(1,…,1)), independent of the limiting log drift ratio. To verify it, impose floors u_i≥v_i for any fixed nonnegative v_i with Σv_i<1. Replace e_i by f_i+ceil(v_iT/a_i)−1 with f_i≥1, using max with zero for the subtracted shift. This converts the shell to a fixed-width shell of the same exponent problem at T'=(1−Σv_i)T+O(1). The second-order expansion is valid as T'→∞; comparing leading shell volumes gives conditional probability (1−Σv_i)^(k−1). Those joint upper-orthants characterize the uniform simplex measure; at Σv_i=1 or above the limit follows by monotonicity. Repeating the calculation with a logarithmic subshell of any fixed positive width gives the same orthant probabilities and a factor equal to its relative width. Hence the independence claim follows.

Both limits fix the support and are about distinct reduced signed wheel phases. There is no uniform statement here as the primorial size grows, and no assertion about actual prime gaps.
