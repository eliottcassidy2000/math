# Resonant irrational slopes give a marked Poisson hit law

The [irrational reciprocal-clock calculation](https://github.com/eliottcassidy2000/math/commit/a735640e9b8b21ec04923674fc75e86bc443754e) gives independent finite layers for one transcendental slope. There is an exact joint extension for several rational-affine slopes of the same transcendental number. Coincident poles do not give independent clocks: they give explicit simultaneous-hit marks, and the different marks have independent Poisson counts in a remote logarithmic bank.

Let α be transcendental, α_i=λ_iα+μ_i∈(0,1) with λ_i>0 and μ_i rational, and for slope i retain an arbitrary periodic set of moduli with period Q_i. Label a layer j≥1 of slope i by the rational pole s=(j+μ_i)/λ_i; its hits are n=floor(λ_i(α+s)m) with m passing the filter. Let J→∞ and count the hits with s∈[J,e^τJ] for fixed τ>0. The finite-bank laws use natural density on integers n first, then the limit in J. Logarithmic density gives the same finite-bank laws.

## The finite mark table

Choose an integer D>0 such that D/(Q_i λ_i) is integral for each i. At a given pole s, the active labels are exactly those i for which λ_i s−μ_i is an integer (positive for all large s). The common torus coordinate is
```
x_s = { n / [D(α+s)] }.
```
For active slope i, place a center at λ_i t/D mod 1 for each integer 0≤t<D/λ_i, retaining only those t mod Q_i in its modulus filter. Put the label i on each of its retained centers. A hit occurs in the interval of length 1/[D(α+s)] immediately preceding a retained center. Indeed m=ceil(n/[λ_i(α+s)]) and the hit requires m−n/[λ_i(α+s)]<1/[λ_i(α+s)]; the same ceiling also determines the label t mod Q_i. The displayed common denominator simply rescales these ceiling intervals.

Distinct centers stay uniformly separated because the set of possible centers is finite. Thus for all large s the intervals at distinct centers are disjoint; coincident centers carry all their labels together. For every nonempty subset A of slope labels, let c_A(s) be the number of centers whose exact label set is A. The probability of this mark at the pole is exactly c_A(s)/[D(α+s)].

For any finite set of distinct rational poles the coordinates x_s are independent uniform. A rational linear relation involving 1 and the reciprocal frequencies would give a rational polynomial vanishing at α after multiplying the linear denominators. Transcendence makes that polynomial identically zero, and evaluating at each formal pole forces each reciprocal coefficient to vanish. Weyl equidistribution then gives the torus statement; the intervals have null boundary.

## Remote limit

Choose an integer period P with all λ_i P integral. The pole set, regarded as the union of the two-sided rational arithmetic progressions, and the table c_A both repeat mod P; positivity of j no longer matters in a remote bank. For each A the expected number of marks tends to
```
τ · ρ_A,   ρ_A = (1/(DP)) Σ_(s in one pole period [0,P)) c_A(s).
```
This follows by a harmonic sum on each progression s_0+P Z. The sum of squares of the per-pole nonempty probabilities is O(1/J), since there are O(J) poles and their probabilities are O(1/J). Independence across poles now gives independent Poisson(τρ_A) counts for the different nonempty marks, by expanding the finite joint probability generating product. Each slope's hit count is the sum of the counts of the marks that contain it.

For example take 0<α<1/2, slopes α and 2α, with all moduli allowed. At an integer pole the second hit is exactly the first one restricted to even modulus, since the two candidate moduli differ by a factor of two. On the half-integer poles only the second slope is active. With D=2 and P=1 the two private marks and the simultaneous mark all have rate 1/2 per unit log width. Thus both marginal count limits have mean τ, but their covariance is τ/2. The simultaneous mass is real; separate marginal Poisson clocks would discard it.

This is a joint finite-bank/remote-window statement for periodic marked selectors and transcendental α. It is not a claim of a joint Poisson law at quadratic α or for arbitrary phases.
