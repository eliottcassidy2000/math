# The bounded-reversal Hamilton spectrum has sharp exponent 2k−1 for every k

[Euler's general upper bound](./chan-pak-bounded-reversals-all-orders-sparse-spectrum.md) and [Shannon's two-reversal exact exponent](./two-reversed-arcs-complete-hamilton-formulas-and-log-cubed-spectrum.md) suggest the lower bound for more reversals. It holds for **every fixed k**: the set of Hamilton counts ≤X from reversing at most k arcs in a transitive tournament has size Θ_k((log X)^(2k−1)). For the lower bound use just a crossing matching of k reversed arcs, with an ordered box of asymptotically distinguishable gap vectors. The arithmetic step uses the effective lower bound for linear forms in logarithms; the rest is a marked-run calculation.

## The positively supported monomials that name the gaps

Order the endpoints a₁<⋯<a_k<b₁<⋯<b_k and reverse each pair (a_i,b_i). Let g_j≥1 be the number of ordinary labels in the j-th of the 2k−1 internal gaps. If one keeps a chosen ordered list of used backward arcs, it splits a path into increasing runs. For any gap, the number of runs that can take an ordinary label there equals one plus the number of *used* backward arcs spanning it, independent of the order of those arcs. This follows by counting run starts to the left minus run ends to the left; a used backward arc adds a start at its low endpoint and subtracts an end at its high endpoint. The low/high separation ensures every chosen order of backwards blocks admits these runs.

Assign each as-yet unused marked endpoint to a legal run. Inclusion-exclusion removes the forbidden forward use of each unused reversed pair. If such a forward use is forced, its endpoints must be consecutive in their chosen run; this removes that run from every intervening gap. The total Hamilton count is consequently a fixed finite integer linear combination of products ∏_j c_j^(g_j), with c_j in {0,1,…,k+1}. Terms with zero base disappear since all gaps are positive. Combine duplicate base vectors and delete zero coefficients.

Let b_j=1+number of all reversed arcs spanning gap j, and I_i={i,i+1,…,k+i−1} for the gaps spanned by (a_i,b_i). The top base vector b occurs with coefficient k!: all backwards blocks are used and the run gaps have no forbidden forward arcs left. For every i the vector b−1_(I_i) also occurs with positive coefficient. Indeed use every backward arc except i and put the unused a_i in the first run and b_i in the last run; for k≥2 those runs are distinct, so this assignment needs no forward correction. No term with a different omitted set can have this base vector: every omitted arc removes one choice somewhere in each gap of its interval, and no distinct I_l is contained in I_i. For the one omitted arc i a nonempty forward correction removes an additional choice on I_i, so it cannot cancel this coefficient. At k=1 the omitted term with no correction is simply the increasing path, contributing the base 1. This proves actual presence, not just a formal candidate list.

## A box where all distinct base vectors can be decoded

Choose a positive real direction u in gap space off the finitely many hyperplanes where two vectors of log bases evaluate equally. Take a small fixed positive box around u on which these log-linear forms are strictly separated with a common positive lower bound on their pairwise differences, and then dilate the box by T. On all lattice points of this dilated box, monomials have one common strict order of magnitude and consecutive terms differ by factors at least exp(cT).

Suppose two gap choices in this box give equal Hamilton counts. Compare their largest monomial. If its values differ, equality forces their ratio to be exponentially close to one, because every remaining term at either point is smaller than its own leading term by exp(−cT). But a ratio of the two monomials is a product of fixed positive integers to integer powers of size O_k(T). For a nonunit such ratio, the [effective linear-forms-in-logarithms bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2413.pdf) bounds its distance from one below by a negative power of T (or, equivalently, does so for its nonzero logarithm). Polynomial separation contradicts exponential closeness. Thus the leading monomial agrees exactly. Subtract it, including its coefficient, and repeat; the finite iteration also handles negative aggregate coefficients by taking absolute values in the error estimate. All supported base-vector products then agree exactly.

## The k+1 named products suffice

Let x_j be the differences of two gap vectors. Agreement on b and b−1_(I_i) gives, for every i,

    ∏_(j in I_i) (b_j/(b_j−1))^(x_j)=1.

Divide consecutive relations, i and i+1. Since the left endpoint gap has b_i=i+1 and the right counterpart gap has b_(k+i)=k−i+1, this gives
     
    ((i+1)/i)^(x_i) = ((k−i+1)/(k−i))^(x_(k+i)),    1≤i<k.

Two different ratios of positive consecutive integers are multiplicatively independent. Each is primitive in the multiplicative group of positive rationals: a nontrivial rational power with integer exponent at least two cannot have reduced numerator and denominator differing by one. Thus dependence of two such primitive ratios would force equality (both are >1), by their prime exponent vectors. Therefore all these outer variables vanish except possibly the pair for i=k/2 when k is even, where the two variables must agree.

If k is odd, any original interval relation now kills the central variable x_k. If k is even, each I_i contains the central gap and exactly one of the two surviving outer gaps, and their ratios (k+1)/k and (k/2+1)/(k/2) are again multiplicatively independent. Both variables vanish. The k=1 central relation is immediate. This proves injectivity on the chosen box for all sufficiently large T.

The box has Ω_k(T^(2k−1)) integer choices and all counts are ≤exp(C_k T) by the finite monomial expansion. Taking T proportional to log X finishes the lower bound. The matching upper bound is Euler's and holds even with shared endpoints. The constants here are not uniform as k grows; this does not fill the unrestricted Chan–Pak spectrum. It provides an exact capacity exponent for each fixed edit budget.

Archive comparisons: the [two-cell chord exchange](./chord-arc-chan-pak-two-cell-exchange-consecutive-odd-pairs.md) uses cancellation of individual charges at fixed area; the [Perron run series](./chorded-cap-tournament-blowup-perron-linear-term.md) organizes runs when the whole base blows up; the [even-forest prime selector](./chord-prime-hamilton-fourier-even-forests.md) uses a different expansion of the same unmarked count. Here monomial dominance plus the logarithmic lower bound allows reconstruction of the named physical gaps.
