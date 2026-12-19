# Two bits per step on the nilpotent part of the polynomial Chan–Pak clock

For the nested update Bf(k)=k²f(k)+k(f(k+1)−f(k−1)), **integral polynomial input enters the stable image modulo 2^s after at most ceil(s/2) wrappers**. Oddness is not needed for this bound. The proof distinguishes integral-polynomial or analytic branch data from arbitrary function values. It does not contradict [Euler's unrestricted counterexample](https://github.com/eliottcassidy2000/math/blob/36ab88f9d1edf0aedc2096693d42c2e38b88417d/research/euler-chan-pak-full-vector-stable-entry-caveat.md).

## Analytic parity blocks

Use e(x)=f(2x) and o(x)=f(2x+1), in the 2-adic Tate algebra R=Z₂⟨x⟩ (power series whose coefficients tend to zero 2-adically). Write the update as
```
e' = A e + C o    ; A e=4x²e(x), C o=2x(o(x)−o(x−1))
o' = D e + E o    ; D e=(2x+1)(e(x+1)−e(x)), E o=(2x+1)²o(x).
```
These are bounded integral operators on R; E is invertible because 2x+1 has an integral convergent inverse. There is a unique integral graph operator G:R→R satisfying
```
G = E⁻¹(G A + G C G − D).
```
The right-hand side is a 2-adic contraction in the operator norm, since A and C are divisible by two. Iterating from zero constructs G; its graph o=Ge is B-invariant. Its even-block operator is N=A+C G.

Here is the extra bit that fails for raw vectors. Modulo two on R/2R=F₂[x], E is 1, so G≡−D≡−(shift₊−1), while C/2=x(1−shift₋). The product (1−shift₋)(shift₊−1) is shift₊+shift₋−2, zero **as an operator on polynomials mod two**, since x+1 and x−1 are literally the same substitution there. Hence (C/2)G≡0 mod two, and N is divisible by **four** in the Tate norm.

## Entry, not just decay of a selected vector

With y=o−Ge the operator reads e'=Ne+Cy, y'=Uy, U=E−GC. Since U≡E mod two it is invertible. The graph e=Jy with
```
J = Σ_{r≥0} N^r C U^(−r−1)
```
is invariant (J U=N J+C). Thus the two graphs split the update, and each further step multiplies the nilpotent part by a factor divisible by four in R.

For comparison with the [finite argument-vector clock](https://github.com/eliottcassidy2000/math/blob/a07119824236cf43f6d8c05876454fbe1a311c2d/research/euler-chan-pak-dyadic-clock-linear-entry.md), all the graph constructions also exist in the ordinary supremum norm on functions of x: translations and multiplication are continuous there, C still contributes one factor of two, E is a pointwise unit, N contributes at least one bit, and all fixed-point and inverse series still converge. Modulo 2^s these constructions preserve the submodule of branch functions periodic in x mod 2^(s−1), since each multiplier is a polynomial in 2x (or the factor 2x+1) and each shift preserves periodicity. Consequently the evaluated stable component is in the stable image of the original finite clock. For analytic input the evaluated nilpotent component vanishes after ceil(s/2), using its stronger four-adic gain upstairs. This proves the advertised bound for integral polynomials, including the two odd starting cover polynomials. It says nothing about realizing prescribed exact Hamiltonian-path counts.
