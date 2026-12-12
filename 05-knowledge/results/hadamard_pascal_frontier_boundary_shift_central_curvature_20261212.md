# The Pascal frontier's central shift and the first curvature correction

The [sharp tilted-tail calculation](https://github.com/eliottcassidy2000/math/blob/d379b9550e9860c37b1d2fd26b49fab803e0c91e/05-knowledge/results/kaczynski_pascal_frontier_sharp_tilted_prefactors_20261212.md) retains the height-one bank charges B(j). In the central regime their effect can be separated exactly from the symmetric dice:
```
 Front(D)/(Δ^n B∞) = P(S_n+L≤D).
```
Here n=height−1, S_n sums n independent uniform integers on {0,…,Δ−1}, B∞ is the terminal constant of B, and the independent bounded boundary step L has mass (B(j)−B(j−1))/B∞ at j. This follows directly from the coefficient kernel, with B(j)=0 below its initial support. In particular the seemingly asymmetric boundary charge is one small random shift of an otherwise symmetric clock, not a change to all n digits.

Let μ=(Δ−1)/2, σ²=(Δ²−1)/12, κ₄=E[(X−μ)^4]−3σ⁴ for one die. For integer D in a bounded standardized central window set
```
 x=(D+1/2−nμ−E[L])/(σ sqrt(n)).
```
Then the exact first curvature correction is
```
 Front(D)/(Δ^n B∞)
 = Φ(x) + φ(x)/n · [ (1/24−Var(L)/2) x/σ²
                    − κ₄ (x³−3x)/(24σ⁴) ]
        + O_Δ,B(n^(−3/2)).
```
Thus the midpoint shift is E[L] after the usual 1/2 lattice correction. The next boundary dependence is only Var(L); the remaining curvature comes from the fourth cumulant of the uniform digit and the lattice mesh itself.

## Derivation

For the sum alone, center its symmetric one-step characteristic function and expand log through degree four. In Fourier inversion, on a shrinking neighborhood write the integrand as its Gaussian times 1+κ₄ t⁴/(24σ⁴ n) in rescaled frequency; integration of the Taylor remainder is O(n⁻²) in the bracket of the local mass. Symmetry removes odd terms and span one makes the remaining frequencies exponentially small (or Gaussian-small just outside the shrinking window). Thus with lattice mesh a=1/(σ sqrt(n)), the mass at standardized y is
```
 a φ(y)[1 + κ₄ (y⁴−6y²+3)/(24σ⁴ n)] + O(n^(−5/2)).
```
Sum through the last atom, controlling probability tails outside a sqrt(n) log n window by the bounded-step exponential estimate. The local error sums to O(n⁻² log n). Midpoint summation replaces the leading lattice sum by the integral through y+a/2 minus a²φ'(y+a/2)/24. Integrating the fourth Hermite correction gives −(x³−3x)φ(x) at the cutoff; the mesh error of that term is of higher order.

Finally average this expression over the bounded L, shifting the argument by −(L−E L)/(σ sqrt(n)) from the displayed x. Its linear term vanishes, and the second derivative Φ''(x)=−xφ(x) yields the contribution −Var(L)xφ(x)/(2σ² n). This establishes the formula with the stated central remainder. No optimization is being replaced by an asymptotic: the random-shift identity is exact.
