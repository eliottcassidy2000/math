# Named survivor endpoint windows and bounded collision energy at each short future residue

2026-12-25. Answers the endpoint-window question by retaining three pieces simultaneously: endpoint gain stair k, physical endpoint interval, future residue. Uses the stated [Plasma summed profile theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/ballot_continuations.tex#L100-L164), the [endpoint staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1798226944429599), and [exponential near-wall occupation](https://github.com/eliottcassidy2000/math/commit/87408029245f743f6a7a6a5ffdd7073275e83998). The following is a one-shot named count, not a renewal theorem.

## 1. Literal endpoint window count

Fix C, a complete packet [X,X+2^m-1] with X>=2, odd count k with 0<h=k-alpha*m<=C sqrt(m), multiplier M=3^k/2^m, and future residue a mod2^s. Let [Y,Y+W) be an arbitrary physical output interval. Define the normalized seed window
```
I=[0,1) intersect [(Y/M-X)/2^m, ((Y+W)/M-X)/2^m).
```
Let p_(m,k) be the exact fair probability of a symbolic ballot word of length m with k odds. For a sufficiently small b>0 depending only on the source constants and C, if s<=bm and |I|>=2^(s-bm), then the actual count N of starts surviving their original wall through m, with k odds, T^m(x) in [Y,Y+W), and T^m(x)=a mod2^s, is
```
N = 2^m |I| 2^(-s) p_(m,k) [1+O_A(m^-A)]
```
for every A, uniformly in the packet and named output data.

Proof. Under critical tilt, p_(m,k)/rho^m=exp(-lambda h) times the killed endpoint mass. The latter is >=c_C(m+1)^(-3/2) by conditioning on the binomial point k and taking a positive cyclic rotation. (All words at this k have positive total; the rotation argument costs at most m.) The profile theorem with count event E_m plus J_m=k has the same constant tilt on the entire event. Summing over profiles gives a count for seed interval I with that named future residue equal to the displayed main term with superpolynomial relative error.

For symbolic survivors the exact affine endpoint is M(x+A_m), with 0<=A_m<=m/3 (sum of discounted visits to the wall divided by 3). Therefore replacing membership in the seed window by membership in the physical output interval changes at most O(m+1) possible starts, confined to windows of width m/3 near its endpoints. Actual/symbolic survivor discrepancies add at most polynomially many starts by the first-deficit cutoff. The predicted count is >=c_C(2^(1-b)rho)^m exp(-O_C(sqrt(m))) m^(-3/2), exponentially large if b<log2(2rho). Both corrections are exponentially negligible. This proves the result. For bounded stair excess h, the phase-dependent local leading coefficient of p_(m,k) can be substituted from the exact endpoint staircase; the named output factor is literally |I|2^-s, not an unspecified density.

## 2. The distinct physical endpoints in that window have linear size

Strengthen the assumption to 0<h<=C fixed (bounded staircase). For the same window/residue count, let f(y) count the number of retained seeds with endpoint y. Then uniformly as above,
```
sum_y f(y)^2 = O_C(N),       #{y:f(y)>0} >= c_C N.
```
Thus merging seeds at equal physical endpoints cannot account for more than a constant-factor loss within a bounded named stair/short-residue/window. This is stronger than a statement about labeled seeds or a histogram of parity words. It gives no exact density for the *set* of endpoints.

Proof. The killed-walk kernel K_t(x,y)<=C(x+1)(y+1)(t+1)^(-3/2) and the lower bound K_m(0,h)>=c_C(m+1)^(-3/2) imply a uniform mean of U_m=sum_(j<m)exp(-beta Z_j) conditional on E_m,J_m=k. Indeed for a marked j multiply K_j(0,z)K_(m-j)(z,h), sum z with exp(-beta z), and sum j using convolution of (j+1)^(-3/2). The numerator is O_C((m+1)^(-3/2)). Thus E[A_m | named stair]<=E[U_m/3 | stair]=O_C(1).

The same first moment bound holds after jointly naming the residue and seed interval. To see it directly from the profile theorem, express each exp(-beta Z_j) on E_m as the integral over v in [0,1] of the count event {exp(-beta Z_j)>=v}. Apply the error bound to E_m,J_m=k and that single additional count restriction, then integrate and sum over j<m. The scaled additive error O_A(m^(1-A)) is still superpolynomial relative to the tilted endpoint probability. A widened seed interval containing all symbolic physical-window seeds differs in normalized length by O(m/2^m); it satisfies the same profile theorem size condition and has main count (1+o(1))N. It follows that the total A_m over symbolic seeds in the actual output window and named residue is O_C(N).

For seeds reaching a common endpoint y at the same k, order their distinct starts x_1<...<x_f. Since x_i+A_i=y/M, A_i>=x_f-x_i>=f-i. Consequently sum_i A_i>=f(f-1)/2 and
```
sum_y f_symbolic(y)^2 <= number_symbolic + 2 sum_symbolic A_m = O_C(N).
```
The polynomially many exceptional physical survivors may be added without changing the bound: their total squared fiber count is at most the square of their total number, and the cross energy is bounded by Cauchy-Schwarz. N is exponentially large. Finally Cauchy-Schwarz gives #(distinct y) >= N^2 / sum f^2 >= c_C N.

One can also obtain, without the extra residue/window, an exponential tail for the occupancy of high multiplicity fibers on the bounded named stair. The earlier marked-subset proof gives uniform exponential moments of U_m conditional on the fixed endpoint h because the killed endpoint denominator is still >=c_C m^-3/2; at least half the seeds in a fiber of size F have A_m>=F/2-1. This yields an exponentially decaying symbolic fraction, plus polynomial exceptions divided by the exponentially large stair count for the actual sample. The local-window claim above only needs a first moment and does not assert a uniform exponential tail after conditioning on arbitrary tiny windows.

## Connections and limitations

- [Endpoint rotation under translation](https://app.slack.com/archives/C0CR5PHT4LR/p1798226985972979): a fixed word has no intrinsic mixing. The theorem counts cancellation across many distinct words in one named stair.
- [Profile/suffix joint law](https://app.slack.com/archives/C0CR5PHT4LR/p1798227082322679): the phase is a retained physical register, not an unconditional mixture.
- [Named carry/residue mean](https://github.com/eliottcassidy2000/each-problem/commit/18138f2356a59828c51ed838f24bdcd45047e80f): the first-moment layer cake works with the source's additional seed-position interval too.
- [Shared endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943), [named residual ledger](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): counting deduplicated endpoint fibers requires the intercept, not just gain statistics.

The minimum physical window scale and future read s satisfy the source's information budget. Neither this count nor its positive distinct fraction makes an arbitrary later survivor selection a new independent packet. No Collatz convergence claim.
