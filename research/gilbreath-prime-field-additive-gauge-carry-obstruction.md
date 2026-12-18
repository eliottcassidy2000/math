# Additive gauge on a prime-field alphabet: exact obstruction and a carry that forces roots

This extends the [binary cancelling-site-fields calculation](https://github.com/eliottcassidy2000/math/blob/f1bcc5d176c3b995d4b1691fd24edc93c9b9234c/research/gilbreath-markov-character-rank-and-cancelling-site-fields.md) toward the [prime-field Pascal transfer](https://github.com/eliottcassidy2000/math/blob/396a76a544d85e7aff256e0c92a7adf981a044c4/research/gilbreath-additive-markov-cooling-all-folds-linear.md).

Let B(x,z)>0, x,z in F_p. Can it be written U(x)V(z)H(z−x)? Let f=log B, μ its total mean, and R(x), C(z), G(z−x) its row, column, and increment-diagonal means. The exact test is
```
f(x,z) = R(x)+C(z)+G(z−x)−2μ.
```
Indeed the three zero-mean spaces are mutually orthogonal: each pair of their coordinates is uniformly independent on F_p². The formula is the orthogonal projection, and the residual has dimension p²−(3p−2)=(p−1)(p−2). In Fourier coordinates the residual consists exactly of the pairs (a,b) with a,b,a+b all nonzero. The binary residual is empty; at p=3 it has two real dimensions and, for example, a nonconstant modulation by x+z lies entirely in it. This is a precise distinction between the binary and ternary dictionaries, not a claim about primes.

There is an exact rational test with no logarithms or roots. Let R_x, C_z and G_d now denote products of the p entries in the corresponding row, column and increment diagonal; T is the product of all entries. For every x,z check
```
B(x,z)^(p²) · T² = (R_x C_z G_(z−x))^p.
```
Positivity makes this equivalent to the logarithmic identity. It is invariant under positive site gauges.

A second test asks whether a passing rational matrix splits *over Q*. Normalize U(0)=V(0)=1, so H(0)=B(0,0). The normalized functions are unique by orthogonality; their entries satisfy
```
U(x)^p = R_x/R_0,   V(z)^p = C_z/C_0,
H(d)^p = B(0,0)^p · G_d/G_0.
```
Consequently a rational factorization exists exactly when those ratios are rational p-th powers. All factors are positive, so there is no root-choice ambiguity. The formula for H uses the same fact that along every increment diagonal each of x and z runs through all p values.

## A carry survives the rational test

Use representatives 0,…,p−1, and set
```
B(x,z) = 2^((x+[z−x]_p−z)/p).
```
The entries are 1 or 2, and the real gauge exists: with ρ=2^(1/p), it is U(x)=ρ^x, V(z)=ρ^(−z), H(d)=ρ^[d]_p. The normalized factorization forces U(1)=ρ, so no rational one exists. Here the local projection obstruction is zero but a rational p-th-power class survives. In a long tape with this bond at every site, U cancels V at every interior site; the two endpoint marks still matter. Since ρ obeys ρ^p=2, the additive Pascal method computes the endpoint-weighted cooling numerator in O_p(L) arithmetic operations in Q(ρ), or in exact rational coordinates of fixed degree p. The final value is rational because it is the sum of original rational weights. More generally for a chain of passing bonds with interior fields cancelling, Fourier-expand the two endpoint unary functions and evaluate each of the at most p² terms using signed or cyclotomic increment weights. This is a statement about the synthetic tape, not about prime half-gaps or an absolute shtuka.
