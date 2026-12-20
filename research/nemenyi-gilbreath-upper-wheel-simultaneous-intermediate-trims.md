# Almost every prime wheel obeys the trim law simultaneously

Fix η>0 and 0<κ<1. For all but an O_η((log X)^(-η/4)) fraction of primes p∈[X,2X] in **each** lane p≡1 or 2 mod 3, the local veto count satisfies
```
B_e((p−δ)/3+e) = (1+o_(η,κ)(1)) e log(X/e)
```
simultaneously for every integer (log X)^(2+η)≤e≤X^(1−κ), where δ=p mod 3. The exceptional set is independent of e. This fills the intermediate gap between the [polylogarithmic prime average](https://github.com/eliottcassidy2000/math/commit/6196bc1b92954dfadfeebba6785b0de492aa2f05) and the [square-root pointwise law](https://github.com/eliottcassidy2000/math/commit/3a65117a93532a777fe5005f86787fa12be27e1e). It is a claim about counting local vetoes, not realizing any prime window.

## Recenter before interpolating the trim

Set k=(p−δ)/3. The [divisor ledger](https://github.com/eliottcassidy2000/math/commit/7d9a065871729e6a1bbc0d1252147370ab5c250d) before its small-displacement correction is exactly
```
D_e(k) = Σ_{(k−e)/2 ≤ n ≤ (k+e)/2} τ(n).
```
Indeed n=(r−s)/2 runs over these integers once, since s ranges from 0 to 2e in the parity of r=k+e. Thus for a fixed wheel D_e(k) is nondecreasing in e. We do not need monotonicity of B_e itself. The signed correction is −e log e+O(e), uniformly, by the pointwise argument.

Write L=log X. For e≤c√X with a sufficiently small fixed c, let Y=ceil((k−e)/2)−1 and U=floor((k+e)/2)−Y, so U is e or e+1. Using Δ for the usual unweighted divisor error,
```
D_e(k) − e log X = Δ(Y+U) − Δ(Y) + O(e+L).
```
Here Y≍X and the O(L) absorbs the inclusive endpoint. For a fixed e within a lane each integer Y has multiplicity at most two among k, so at most two among the selected primes. For each U apply the classical short-interval estimate as stated in [Ivić–Zhai, equation (2.3)](https://arxiv.org/pdf/1209.0872#page=3), with interval length comparable to X:
```
∫ (Δ(x+U)−Δ(x))² dx ≪ X(U L³+L⁴).
```
Use finitely many dyadic x-intervals if necessary. The discrete sum obeys the same bound: for integer U, on [m,m+1) the divisor-window sum is constant, and the difference of smooth main terms varies by O(U/X). Dividing the integer bound by the prime count ≍X/L in either lane (prime number theorem for the fixed progression mod 3) gives the mean square error for the Δ increment as O(e L⁴+L⁵). No equidistribution of Δ along primes is needed.

## One exceptional set for all trims

Put E=ceil(L^(2+η)) and ε=L^(−η/4). Take a geometric grid of integer trims from E to floor(c√X), mesh at most 2ε times its local trim, including the endpoints. For any grid trim v≥E, Chebyshev and the preceding bound show that the fraction of primes with |D_v(k)−vL|>C ε vL is O(L²/(ε² v)); the deterministic O(v+L) term is harmless because ε L may be small if η is large, so use instead the cutoff C(ε vL+v+L) in that case. Taking the union costs only
```
O(L²/(ε³ E)) = O_η(L^(−η/4)),
```
since the reciprocal grid sum is O(1/(εE)) whenever εE≫1. (These exponents satisfy εE≫1 for every η>0.) Off this exceptional set, monotonicity between consecutive grid trims gives D_e(k)=eL+O(ε eL+e+L) for every e in the whole intermediate range. Subtracting the correction, and using log(X/e)≍L there, yields relative error O(ε+1/L).

For c√X≤e≤X^(1−κ), the pointwise divisor hyperbola gives an absolute O(e+√X) error for every wheel, hence relative O_(κ,c)(1/L). This overlaps the lower range and needs no new exceptional set. The simultaneous conclusion depends on centering the named divisor window before interpolating; applying a separate first-moment bound for every trim would not give it.
