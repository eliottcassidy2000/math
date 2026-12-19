# Sharp fifth-order deficit in the uniformly thin ordered-bin corridor

[Euler's adaptive thin splice](https://github.com/eliottcassidy2000/math/blob/e7eac0a24166ed98c70726e20440fcaaa814478c/research/absolute-shtuka-ordered-bin-clock-adaptive-thin-splice.md) attains the physical deficit 1/(3B³)−2/(5B⁵)+O(B^-6) at a low-width seam. The coefficient is **optimal within every fixed uniformly thin corridor**. More precisely, at initial total B and last width a with aB=1+O(B^-1) and aB>=1, the infimum of exact deficits among continuations staying in
`1/2 <= (last width)(total width) <= C`
for fixed C>1 is
```
1/(3B³) + (3/5−aB)/B⁵ + O_C(B^-7)
```
(with the constant also depending on the starting O(B^-1) bound). Keeping the actual starting mass aB rather than replacing it by one gains a full order in the error. This theorem does not prevent a better global finite optimizer from leaving every uniformly thin corridor.

## A local inequality that can be summed

At current total u let x=au, denote the new width by b and set y=bu, delta=u^-2. Feasibility is x(1+delta*y)>=1. Uniform thinness gives x,y in a fixed compact subset of (0,infinity) for large u, since the next state is y(1+delta*y) and is also in the corridor. In units of u^-3, the exact step deficit is
```
delta*y² / [(1+delta*y)^2 (x+delta*y/(1+delta*y))].
```
Use the potential
```
P(a,u) = 1/(3u³) - a/u⁴ + 3/(5u⁵).
```
The residual of the exact step plus P(b,u+b) minus P(a,u), in units of u^-3, expands uniformly as
```
delta (y-x)²/x
 + delta² [6y²-3y-2y³/x-y³/x²]
 + O_C(delta³).
```
For clarity the normalized next potential is
`(1+delta*y)^-3/3 - delta*y(1+delta*y)^-4 + (3/5)delta(1+delta*y)^-5`.
At y=x the second coefficient is 4x(x−1), and replacing y by x costs at most O_C(|y−x|) in that coefficient. Completing the square absorbs this perturbation with half the leading quadratic and an O_C(delta³) loss. Feasibility makes x>=1−O_C(delta). Thus the normalized residual is bounded below by
```
delta (y-x)²/(2x) + 4delta² x(x−1)_+ − O_C(delta³).
```
This prices both abrupt width changes and prolonged excess above the minimum. The errors sum to O_C(B^-7) in physical units: each is O_C(u^-9), the step length is comparable to 1/u, and comparison with the integral of u^-8 applies. The exact stopping deficit is greater than P at a final state in this corridor (it is of order u^-1 there). Summing proves the lower bound for every finite corridor continuation, with optional nonnegative accumulated penalties.

## Euler's rule matches the refined boundary value

Take Euler's rational step b=u^-1−u^-3+2u^-5 at each state. It sets the next x to 1+O(u^-6), keeps it at least one and is legal. After the first step we have y−x=O(u^-2), and the second bracket in the residual is O(u^-2) by its value at y=x. Hence the residual in local units is O(u^-6), with total physical cost O(B^-7). On the first step y−x=O(B^-1) from the assumed initial mass, so its physical residual alone is O(B^-7) as well. The potential and exact stopping deficit tend to zero as the total tends to infinity; arbitrarily long finite rational continuations approach the same upper bound.

This sharpens the thin side of the splice only. The missing global lower bound must still handle an exit from the corridor and its cost relative to the interior finite clock credit.
