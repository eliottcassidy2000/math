# Fourth moments pay for a better confidence bound in the Pell gap recursion

Combine the [fourth-moment circuit count](https://github.com/eliottcassidy2000/math/blob/f6b67fce6ef7598758bc1aa546c07e5780efc238/research/square-sum-many-prime-offsets-fourth-moment-gap-bound.md) with the [linear-overhead intersection recursion](https://github.com/eliottcassidy2000/math/blob/0be3ac790d5d4783fccb02a4bd20182f94cb6ff4/research/square-sum-pell-gap-recursive-intersection-linear-overhead.md). In the same fixed-r-first Haar limit, for every 0<ε<1 and all sufficiently large r depending on ε,
```
Pr{Delta > C ε^(-1) r 2^(-r)} ≤ ε
```
with an absolute C. Thus the dependence of the stated confidence bound improves from ε^(-2) to ε^(-1). There is no matching lower bound here.

Reserve k=ceil(log₂(r+1)) independent shifts, with m=r−k initially used and M=2^(m−1). For a fixed interval of length δ, put λ=Mδ. The signed form subbank with first sign fixed has centered count S. By the fourth-moment proof,
```
E S^4 ≪ λ + λ² + 6^(m−1) δ³.
```
Consequently for λ≥1 its empty probability is at most
```
C₁ [λ^(-2) + (3/4)^(m−1) λ^(-1)].
```
This estimate is uniform in the starting point. The expected measure q₀ of missed starting points for the entire initial bank is no larger, by integration and inclusion of the subbank. Signed-to-subset translation does not change q₀.

Use the published conditional intersection schedule C_j=8(j+1)²/ε. Except on total probability less than ε/4, the successive hole measures satisfy q_(j+1)≤C_j q_j². The weighted average of log C_j with weights 2^(-j−1) equals log(1/ε)+an absolute constant. Hence an initial q₀≤c ε for sufficiently small fixed c forces the final measure below exp(−r).

Now take λ=A/ε. For fixed ε and sufficiently large r, the initial fourth-moment bound and Markov show
```
Pr{q₀>c ε} ≤ (C₁/(c A²)) ε + (C₁/(cA))(3/4)^(m−1) ≤ ε/2 .
```
Choose first A large and then r sufficiently large. Here δ=A/(ε M) is of order ε^(-1)r2^(-r) and exceeds exp(−r). As before any final gap exceeding 2δ would leave a hole measure above δ. This closes the tail bound.

The two dependencies are used at different times: the four-label parallelograms determine how cheaply one obtains an initial small hole set, and the later primes square that set as a whole. This is a sequential fixed-sector Hecke limit, not a growing-r statement for actual primes, nor a Dirichlet GRH or Gilbreath conclusion.
