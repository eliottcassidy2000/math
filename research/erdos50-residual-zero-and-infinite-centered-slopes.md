# Erdős 50: a residual zero-dimensional set has both extreme centered slopes

Let ν be the independent-prime logarithmic totient law and B(x,r)=(x−r,x+r). The following set is residual in every interior interval:
```
liminf_{r↓0} ν(B(x,r))/(2r) = 0,
limsup_{r↓0} log(ν(B(x,r))/(2r))/log(1/r) = 1.
```
It nevertheless has Hausdorff dimension zero. Category here is distinct from both length measure and the totient law's measure. In particular the finite positive derivative set is meager, not proved empty.

**Dense upper spikes.** At any finite prime subset sum x, require exactly its inclusions, and all other primes through Y absent. For sufficiently large Y this event has probability C_x ∏_(p≤Y)(1−1/p) ≍_x 1/log Y, by the classical prime product estimate. Independently the remaining positive tail has mean O(1/Y), just by bounding primes by integers. With Y=ceil(r^(-2)), that tail is <r with probability tending to one by Markov. Thus ν(B(x,r))≫_x 1/log(1/r) at all sufficiently small radii. Finite subset sums are dense: the terms tend to zero and their sum diverges, so a finite segment sufficiently far out crosses any given target with arbitrarily small overshoot.

For each positive integer m and each rational ε>0, the union over 0<r<1/m of {x: ν(B(x,r))>r^ε} is open by lower semicontinuity and dense by the finite cores. The intersection for ε=1,1/2,… is residual. Its upper slope exponent is 1, since mass is at most one. Its Hausdorff dimension is zero by the [universal 5r upper bound in the local spectrum proof](https://github.com/eliottcassidy2000/math/blob/a24f019be3e5e2c82688a5e922de58d6e9cd3e2e/research/erdos50-totient-law-exact-lower-dimension-spectrum.md).

**Dense low slopes.** The same spectrum proof and its empty-block argument provide a ν-full set of Hausdorff dimension zero, so ν is singular to length. The differentiation theorem for measures then gives ν([x−r,x+r])/(2r)→0 at length-almost every x. For each m and each ε>0 the union over 0<r<1/m of {x:ν([x−r,x+r])<2εr} is dense and open (closed interval masses are upper semicontinuous). Take a countable intersection with ε tending to zero and intersect the earlier residual set. Open and closed windows in these two arguments cause no conflict: a low closed reading is also a low open reading. The logarithmic coordinate change preserves the zero/infinite centered slopes and these category/dimension conclusions on interior intervals.
