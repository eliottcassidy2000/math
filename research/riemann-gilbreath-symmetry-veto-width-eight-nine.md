# Two symmetry vetoes for strict ideal-moment collisions

The pinned moment thresholds at widths 8 and 9 concern five and six consecutive free offsets. Their classical equal-power-sum solutions are not interchangeable with sign-tape solutions. In particular:

1. A distinct reflected ideal quintuple pair cannot have the same full sign tape at width 8, **even with ties allowed**. No choice of the four common pins changes this.
2. At width 9, any individually reflection-symmetric sextuple of free offsets forces an internal tie. Two such sextuples can give an actual five-moment obstruction with ties (as in [Noether's width-nine construction](https://github.com/eliottcassidy2000/math/blob/39b74fbdac98d551cf1b119168313eab807c2ad1/research/gilbreath-width-nine-five-moment-pascal-obstruction.md)), but not a strict one.

Borrowing or scaling a classical reflected or individually symmetric seed cannot fix these failures. A strict width-eight or width-nine search must screen for the right sort of nonsymmetric ideal pair before searching pins.

## Width eight

Translate so that the common centroid of the free offsets is zero. For a reflected pair the second sorted list is the reversal of the negated first list. Reflection exchanges the two middle gaps of the four internal gaps. Thus it negates the central first comparison; agreement is possible only when the three middle free offsets lie in arithmetic progression.

Write those offsets as m−u,m,m+u, u>0, and write the two outside offsets as e,f. The common first moment forces e+f=−3m. The cubic sum must vanish by reflection. Using e³+f³=(e+f)³−3ef(e+f) gives 3m(−8m²+2u²+3ef)=0. If m=0, then e=−f and the two lists are identical. Otherwise ef=(8m²−2u²)/3. Writing v=(f−e)/2, this means v²=(2/3)u²−(5/12)m²<u², which contradicts f−e>2u. This uses only the odd moments one and three, so it already excludes all reflected counterexamples matching those two readings.

## Width nine

Write the free sextuple around its center as ±a,±b,±c with 0<a<b<c. The five internal gaps are r,s,t,s,r for r=c−b, s=b−a, t=2a. Their first absolute differences are |s−r|, |t−s|, |t−s|, |s−r|. Therefore the middle comparison in the next row is zero independently of the pins and of the second list.

These proofs diagnose the [classical tables and parametric examples](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3) before any search. They do not rule out genuinely nonsymmetric equal-power-sum solutions, such as the source families studied by [Choudhry](https://doi.org/10.5169/seals-66681), from passing the full tape. The exact real threshold and the integer width-seven strict examples are [separate results](riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md).
