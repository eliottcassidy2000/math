# Erdős #40: a joint shift-deficit energy bound at every cap

This complements [Neményi's exact cap 8–11 pentagons](https://github.com/eliottcassidy2000/math/commit/eac602f689cf2c38cefcc25e2fb92b3e846e1eed). It gives an all-cap, arbitrary-dimensional estimate without component-size enumeration. Put c=floor(R/2) for the global ordered sum cap R≥2. Let s_1,…,s_d be distinct positive measured shifts; write x_i for limiting prefix retention and δ_i=1−x_i.

If no nonzero integer relation in the shifts has length (sum of absolute coefficients) at most 2K, then

    Σ_(v∈Z^d, |v|_1≤K) (1−Σ_i δ_i |v_i|)_+² ≤ c.

This is a convex necessary condition, even for a resonant shift bank, where one simply stops the sum before the first possible alias. Also δ_i≥1/c. In particular if the shortest relation has length greater than 2c−2, the whole nonzero tent is sampled, and

    ∏_i (1−x_i) ≥ 2^(d+1) / [(d+2)! c].

For two dimensions this reads (1−x)(1−y)≥1/(3c); equally high retention cannot exceed 1−1/√(3c). For each fixed d, well-separated shifts attain the same power c^(−1/d) by a box of side floor(c^(1/d)). The constants in the displayed all-cap bound are not asserted sharp.

## Finite transport estimate

Let P be a finite nonempty set of size n with ordered sum cap c. Its normalized overlap at a shift t is 1−D(t), where D(t)=|P Δ(P+t)|/(2n). This is a translation-invariant distance from P to its translate, so D(Σv_i s_i)≤Σ |v_i|D(s_i). The square of the overlap is thus bounded below pointwise by the squared positive tent. On the other hand the total squared overlap over all integer shifts is at most c: the count of difference coincidences equals the count of sum coincidences by rearranging the equality of two differences, and Σ_t r_(P+P)(t)^2≤c n². Under the relation hypothesis the formal ball |v|_1≤K maps injectively into real shifts; sum the tent there.

For each s_i the points split into maximal runs of steps s_i. Every run has length at most c, since its central sum counts all its points as ordered first summands. The deficit is the number of runs divided by n, at least 1/c.

## Passing from finite tiles to an actual prefix

The standard repeated-pattern argument gives cap c on every fixed-width interval sufficiently far out: otherwise infinitely many normalized interval patterns above c yield two disjoint equal copies and violate R at the sum of their two translation centers. Partition the tail of a prefix by intervals of integer width W larger than every s_i. Under a uniformly random offset a measured pair of length s_i straddles a partition cut with probability s_i/W. Hence there exists an offset with total crossing loss at most |prefix| Σs_i/W. The discarded finite head gives no limiting cost. The within-block deficits are point-weighted averages; for every v the squared positive tent is convex in δ. Jensen's inequality retains the finite-sum estimate, and then W→∞ gives the claimed bound for any subsequential limiting profile. Axis bounds pass by the same argument.

## A simplex of guaranteed difference energy

When K≥c−1 no positive term lies outside the sampled ball. For f(t)=(1−Σδ_i|t_i|)_+², use an orthant argument: on [0,∞)^d this function is convex. Apply the trapezoid upper bound on each unit cube there (coordinate by coordinate), and sum. Boundary vertices get one half per zero coordinate. Reflect the orthant: the resulting upper bound on the integral is exactly Σ_(v∈Z^d) f(v). This yields

    c ≥ ∫_(R^d) f(t)dt = 2^(d+1) / [(d+2)! ∏δ_i],

by rescaling to the unit simplex. This is why the numerical factor is not sensitive to a rounding convention. For a lower construction, take the box of all sums Σj_i s_i with 0≤j_i<L and L=floor(c^(1/d)); under the relation assumption the box has distinct sites and exactly its coordinate-step overlaps (an unwanted coordinate edge would give a relation of length ≤d(L−1)+1≤L^d≤c; for c≥2 this is ≤2c−2) (take the trivial L=1 box when needed). It has cap at most L^d≤c even for cross pairs of copies. Repeat at separated Sidon anchors to attain each x_i=1−1/L in one infinite set. This does not address the sqrt(N) density required by #40.

## Archive transfers

[Exact autocorrelation tent decomposition](https://github.com/eliottcassidy2000/math/commit/2a4d5355c89848b4d8dfa2ae6ba1113c2daf8827) suggested the tent with explicit discretization. [Crown convolution energy](https://github.com/eliottcassidy2000/math/commit/5be471e9d9a97d5ade2868b484e6d029fe522764) suggested charging actual signed coincidences rather than optimizing one coordinate. [Ten-branch transport support](https://github.com/eliottcassidy2000/math/commit/ea85ebff9498ee293d3ab2fb53c200b41144c921) suggested restricting the physical transport to an injectively read window rather than treating all coordinates as independent.
