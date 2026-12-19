# Three depths remove the logarithmic bias in the Rule 126 contact ratios

The [fractional-linear contact law](https://github.com/eliottcassidy2000/math/blob/8e1636a2acf53f58a87b41cc3467914d0a5a63f6/research/rule126-secondary-contact-ratios-strict-dyadic-monotonicity.md) gives, for either contact and any fixed mantissa t∈[1/2,1], readings

    y_j = w + d(t)/(n+j+b(t)) + O(2^(−γn)),   j=0,1,2.

Here d is bounded above and below by positive constants, b is bounded, and the errors are uniform in t. The same estimates hold for the earlier primary contact ratio by its fixed residual and affine left-terminal formula. A three-depth read at h,h/2,h/4 removes *every* inverse-logarithmic term, not just the leading one. Put u=y₀−y₁ and v=y₁−y₂. Then

    w_hat = y₁ − 2uv/(u−v) = w + O(n² 2^(−γn)),

uniformly over the mantissa. It does not require knowing that mantissa, either profile, or the constants of the underlying contact.

For exact readings, write x=n+b. Then u=d/[x(x+1)], v=d/[(x+1)(x+2)], and u−v=2d/[x(x+1)(x+2)]. Substitution gives precisely w. For actual readings, u,v=Θ(n^(−2)), u−v=Θ(n^(−3)), so the second difference stays nonzero for all large n. Perturbing either difference by ε changes the rational correction by O(n²ε): its partial derivatives have magnitudes 2v²/(u−v)² and 2u²/(u−v)². This proves the claimed error with ε=O(2^(−γn)).

The n² conditioning cost is sharp for this exact three-reading model. On its open parameter region (w,d,x) with d>0 and x>0, the inverse is unique: x=2v/(u−v), d=x(x+1)u, and w as above. At an interior triple varying only y₀ gives ∂w/∂y₀=2v²/(u−v)²=x²/2. Any recovery formula exact on the model therefore has local worst-case amplification at least x²/2. With just two depths, w varies as x varies while y₀,y₁ are kept fixed, since w=y₁−x(y₀−y₁); so two readings cannot generally recover all orders. This minimum claim is for the abstract model with unknown freely varying parameters, not for someone already given the exact Rule 126 carry table or promised the two possible limiting constants.

The conclusion compares the fixed public Rule 126 profiles only.