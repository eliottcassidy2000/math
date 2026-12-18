# A uniform moving gcd-face limit for two-digit Armstrong carries

The [valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/393853f8f594724998123901d57e86b899be1943/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md) counts all marked base–value incidences and gives a triangular radix density. The [prime-oriented fixed-wheel chart](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md) counts only gcd(first digit,second digit)=1 and gives a uniform radix density. These do not conflict. One can move continuously between fixed gcd faces without passing to the bulk weighting.

Put R=√X. Fix ε>0, a squarefree wheel W and a finite list of shifts containing zero. Uniformly over integers 1≤g≤R^(1−ε) coprime to W, restrict to gcd(a,c)=g and to n+h invertible modulo W at each marked shift. Write a=gv, and T=R/g. Then the empirical pair
     
    (√n/R, log v/log T)

converges to uniform measure on [0,1]², on every fixed continuity rectangle, provided the wheel admits any residue pairs. The count in a rectangle with side lengths x and s is
     
    [x s D_W + o_(ε,W)(1)] · (R φ(g)/g²) log T,

where D_W is exactly the fixed-wheel face-g=1 surviving fraction. The o(1) is uniform in g for each fixed rectangle. If gcd(g,W)>1 and the shift set contains zero, no incidence survives, since g² divides n. When log g/log R tends to γ<1, the radix exponent is uniform on [1/2,1−γ/2], independently of radius. These are candidate counts, not counts of distinct composite values or actual primes.

## Moving chart and the wheel

Since a|c(c−1), the full prime powers of a divide exactly one of c and c−1, so gcd(g,v)=1. Use c=vt+1, with t determined modulo g by vt≡−1; then c is divisible by g. Conversely this gives precisely the g-face (up to deleting c<2). The value is n=g²v²+(vt+1)². For each specified residue pair (v,t) mod W and each valid v, the allowed t form a single residue class modulo gW. The ordinary radial bound √n≤xR consequently gives xR/(gW v) choices, plus error after summing:
     
    O_(x,W)(R/g).

Indeed floors cost O(R/g), removing c<2 costs at most one per v, and for v≤xT the radial numerator error is at most (gv)²/(xR)+1. Divide by gWv and sum. Extending xT to T in the main expression costs O_x(R/g) by the harmonic sum over a fixed-ratio end strip.

Because g is a unit modulo W, changing variables (v,t)↦(g v,t/g) is a bijection of residue pairs and carries the n-polynomial to the face-g=1 polynomial. This proves equality of the exact counts of acceptable residue pairs, not an assumption that prime factors act independently.

## Harmonic uniformity for growing g

For an upper radial exponent endpoint s>0 put V=T^s. In any v residue class modulo W, inclusion–exclusion for gcd(v,g)=1 and harmonic summation in an arithmetic progression give
     
    Σ_(v≤V; v chosen mod W; gcd(v,g)=1) 1/v
      = [φ(g)/(gW)] log V + o_(ε,W)((φ(g)/g) log T).
     
Here is uniform error bookkeeping. For d|g, the inner progression after v=dj has harmonic sum (log(V/d))/W+c_(W,residue)+O_W(d/V) when d≤V. Extending the two weighted log sums over omitted d>V costs O_W(τ(g) log R/V). This tends to zero uniformly since V≥R^(ε s) and τ(g)=R^o(1). The progression constants cost O_W(∏_(p|g)(1+1/p)). The extra signed log d sum equals −(φ(g)/g) Σ_(p|g) log p/(p−1). This last prime sum is O((log log(3R))²): split at (log(3R))² and bound the short part by the integer harmonic-log sum and the long part by log g divided by the cutoff minus one.

For an elementary estimate sufficient here, both ∏_(p|g)(1+1/p) and g/φ(g) are O((log(3R))^(1/3)). Sum 1/p over p≤log(3R), deleting the multiples of 2 and 3 except for the two primes themselves. Summing over the remaining two classes modulo 6 costs at most (1/3)log log(3R)+O(1). The sum over larger prime divisors is at most log g/[log(3R) log log(3R)]. Terms of order p^(−2) in the logarithms are bounded. Since log T≥ε log R, these estimates make both displayed errors relatively o(1), and also absorb the radial floor error. Differences of two positive endpoints and the case of an interval starting at zero now give all fixed rectangles.

Finally b=(n−c)/(gv), and on radial ranges bounded away from zero, log b/log X differs by o(1) from (1-\frac12[\gamma+(1-\gamma)(\log v/\log T)]). The small-radius set has arbitrarily small limiting mass. Thus the conditional face laws are uniform on shrinking radix intervals as γ increases, while summing over the differently weighted faces yields the full triangular law. The wheel retains the same factor on each coprime face, not the same full marked law after removing the faces with g divisible by wheel primes.

**Scope.** This is a uniform candidate-chart asymptotic for fixed wheels. It does not provide a prime or twin lower bound, a growing-wheel theorem, or signed Hardy–Littlewood cancellation.
