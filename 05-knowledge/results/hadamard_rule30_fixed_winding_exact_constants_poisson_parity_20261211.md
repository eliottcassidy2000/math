# Exact fixed-winding constants and parity-conditioned Poisson law on the four-tick board

Combine the [two-winding transfer and parity theorem](https://github.com/eliottcassidy2000/math/commit/e871df5957d1a6eb9a426901d29b75f2af892e5c) with the [fixed-defect hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1797012509917779). The leading constants for every fixed winding count are forced by the first one; no additional large census is needed.

Write A_(2r)(w) for the number of labelled unsheared four-tick quadrangulations at width w with exactly 2r winding square faces. Let λ be the zero-winding spectral radius and c the positive constant for A₂(w)~c w λ^w on odd w. Put κ=c/2. Then for every fixed r≥1,
```
A_(2r)(w) = [1+(-1)^(w+r)] (κ^r/r!) w^r λ^w
             + O_r(w^(r−1) λ^w).
```
This identifies the entire leading hierarchy; at r=0 the leading coefficient is 1+(-1)^w.

More generally weight a rotation with f winding faces by z^f and put z=sqrt(t/w), t>0 fixed. Then the number of winding **pairs** converges in total variation to Poisson(κt) conditioned on having the same parity as w. The exact finite-width counts need not obey that parity at every higher defect; the conditional parity is an asymptotic rare-defect law.

## Transfer proof

Use the complete finite seam transfer M(z) without trimming positive winding degrees: retain all face choices, marking each winding square once at its leftmost column. Finite face span makes this a fixed polynomial matrix, and the width-w partition function is tr(M(z)^w). Its zero-cost matrix has the same zero-winding closed components as the transfer in the two-defect computation: a winding face cannot remain in the stored seam indefinitely without eventually being marked. The unique dominant component is period two; hence the only eigenvalues of modulus λ at z=0 are the simple pair +λ and −λ. For complex z sufficiently close to zero, the two isolated eigenvalues give analytic branches f₊(z),f₋(z), and all other eigenvalues remain bounded in modulus by some ρ<λ. Their contribution to the trace is O(ρ^w), uniformly, even if the other roots collide: the trace is the sum of the powers with algebraic multiplicity. By Cauchy's estimate the same exponential bound holds for each fixed coefficient, using a fixed small disk.

No closed walk has just one winding square, by signed flux conservation. The coefficient of z in f₊(z)^w+f₋(z)^w is therefore exponentially small. Divide by wλ^w and let w tend to infinity separately through even and odd lengths. Both linear eigenvalue coefficients vanish. Write
```
f₊(z)= λ[1+κ₊z²+O(z³)],
f₋(z)=−λ[1+κ₋z²+O(z³)].
```
Exact absence of two windings at even widths gives κ₊+κ₋=0. The known positive odd-width coefficient gives κ₊−κ₋=c. So the branches have quadratic coefficients +κ and −κ. In [z^(2r)] of their powers, the largest polynomial degree w^r comes only from taking r quadratic factors. Every other monomial uses at most r−1 nonconstant factors, which gives the error. This proves the exact leading constants.

## Rare winding limit

Let t range in a bounded complex disk and choose any square root z=sqrt(t/w). Flux conservation makes the trace even in z at relevant widths, so no branch ambiguity matters in the result. The eigenvalue expansions give
```
tr(M(sqrt(t/w))^w)/λ^w → exp(κt)+(-1)^w exp(−κt)
```
uniformly on compact disks, along each width parity. The right-hand side is twice cosh(κt) or twice sinh(κt). At real t>0 divide the analogous formula with t replaced by t u by the normalization at t. This is the probability generating function of Poisson(κt) restricted to the compatible parity. Every fixed probability converges, and both the limiting and finite distributions have mass one, which upgrades convergence to total variation along each parity. Thus the finite recurrence's entropy and the leading winding parity survive in a single explicit probability model.
