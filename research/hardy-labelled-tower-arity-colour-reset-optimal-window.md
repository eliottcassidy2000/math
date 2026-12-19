# Resetting every arity residue takes a longer window

Combine the [one-lap rate reset](https://github.com/eliottcassidy2000/math/blob/5a6401be5e65cb31f32e4fd288b85c6a096cd34e/research/hardy-labelled-tower-finite-window-phase-reset.md) and [Shannon's parity anti-period](https://github.com/eliottcassidy2000/math/blob/477b4841d0a0f59f76c502fe1fa14a91f1a6b79a/research/marked-tower-labelled-arity-parity-anti-period.md). For d residue colors of the labeled first arity, a uniform integer size window [cN,N] erases the phase from every color's hit rate if and only if e log(1/c) is a positive multiple of d. One lap suffices for the total hit rate, not for parity. Two laps give the shortest parity reset, n∈[exp(−2/e)N,N], the upper 52.1% of size values.

More strongly, even allowing an arbitrary nonnegative size distribution in a logarithmic interval of width T, erasing the phase in every color requires T≥d/e. At equality the effective hit measure must be normalized uniform log-size. This is a statement about all limiting starting phases, not accidental balance at a single phase.

## Color transfer and optimality

Write z=e log(N/n). The fixed-size profile for the normalized rate of color r is
```
A_r(s) = Σ_(a≡r mod d) F(s−a),    F(x)=exp(2x−exp(x)).
```
It has period d and its m-th Fourier coefficient in that period is
```
(1/d) exp(−2πimr/d) Γ(2−2πim/d).
```
This follows by unfolding the integral; all coefficients are nonzero. If the size design has limiting law ν on x=n/N bounded inside (0,1], the limiting scaled raw rates use the pushforward of x^−1 dν(x) to z. After dividing by its total mass, call this measure μ. The averaged color profile is ∫A_r(s−z)dμ(z). Since Gamma has no zeros on this line, that profile is constant just when all nonzero Fourier coefficients of μ modulo d vanish. By density of trigonometric polynomials this is equivalent to the projection of μ to the circle of circumference d being exactly Haar.

For a uniform integer window μ is uniform in z on [0,e log(1/c)], whose circle projection is Haar exactly for an integer number of laps. For general designs, an interval shorter than d projects to a proper arc, so Haar is impossible. At width d the projection is injective away from its endpoints, and Haar has no atom at the identified endpoints. Thus μ must be uniform on the whole interval. Undoing the 1/x weight shows that the corresponding original limiting size distribution is uniform in x on that multiplicative interval.

Finally, whenever the projected μ is Haar, the same unfolding with an arbitrary bounded continuous test of the centered arity a−τ(n) gives the same integral for each residue, namely (1/d)∫F(−v)test(v) dv. Given height two, the residue is uniform and independent of the centered arity, whose law is −log Gamma(2,1). The exact one-lap Gamma law for the *uncolored* offset can therefore coexist with an unresolved parity bias.
