# The logarithmic cutoff for Granville's dyadic residue packets

This sharpens the [half-exponent residue bound](https://github.com/eliottcassidy2000/math/commit/642cc18b717d85bee44b998c46f389b6587c5a51) in the [growing-wheel random model](https://arxiv.org/html/2612.17568v1). At a typical starting success of expected rank comparable to n, let G be the n-th further retained point. For powers of two M, its residue distribution on the odd classes satisfies

    TV(Law(G mod M), uniform odd) -> 0   if M=o(sqrt(n) log n / log log n),
    TV(Law(G mod M), uniform odd) -> 1   if M/(sqrt(n) log n / log log n) -> infinity.

The estimates are uniform in those starting successes. They apply in particular between successive dyadic ranks. Neither case settles a modulus in a fixed ratio to the stated scale, and there is no claim about actual primes.

## Wheel variance without completing the full period

Put sigma=sqrt(n) log n. On each relevant dyadic block write Q=2R and P=phi(R)/R, comparable to 1/log log n by the prime product estimate in the model. To count candidate endpoints in an interval I of integer length comparable to sigma, restrict to an odd class a mod M. The possible a+Mt, after an affine change modulo odd R, query a consecutive run of H=|I|/M+O(1) integers against the units mod R with a uniform translated start. The odd residues a run over R almost uniformly when M>=n^0.49, because R=n^{o(1)}; the rounding of H differs by at most one and can be bounded by the upper and lower integral lengths. The residual nonuniform fraction O(R/M) causes a negligible moment error even after division by P².

For H consecutive sites in a random translation mod R, let C be the unit count. Its mean is HP and
     
    Var(C) <= HP + O(P² H log(2H)).

Here is the elementary product proof. For h>0 the two-site unit mass is P² C_R sum_{d|gcd(R,h)} a_d, with C_R=product_{p|R}(1−1/(p−1)^2) and a_d=product_{p|d}1/(p−2), a_1=1. Summing the pairs with weight H−h, the multiples of d contribute H²/(2d)+O(H) for d<=H and nothing for d>H. The main term is at most H²P²/2 since C_R sum_{d|R}a_d/d=1; the errors total O(P²H log(2H)) by sum_{d<=H,d|R}a_d <= product_{3<=p<=H}(1+1/(p−2))=O(log(2H)). This last product bound also follows by comparison with the Mertens product used in Section 9 of the preprint. Subtract the squared mean. By Cauchy–Schwarz the mean relative absolute count discrepancy is O(sqrt(1/(HP)+log(2H)/H)), plus the negligible residue/start rounding. It tends to zero if H P tends to infinity. Thus even when a class progression is far shorter than the odd sieve period, its averaged residue error vanishes.

## Put the order-statistic weights back

Concentrate on the endpoints whose expected fresh rank differs from n by <=K sqrt(n); omitted mass is O(exp(−cK²)), for fixed large K. The window has length O(K sigma+Q) by Section 9.1(F4). Split each touched sieve block into intervals of length eta sigma, except for the last short piece. Equivalently one can use only full intervals on an eta sigma grid and discard boundary pieces: the point mass is at most q_i O(1/sqrt(n)), and the expected candidate weight in each boundary piece is O(eta sqrt(n)+Q/log n), so their omitted mass is O(eta) across the O(1) blocks. Here K is fixed and eta>0 is fixed before n tends to infinity.

In each piece, replace the factor f_i(n−1) in the endpoint weight q_i f_i(n−1) by a constant from that piece. The adjacent count probability gradient is O(1/n) as in the [paired proof](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6), and the expected count across a piece is O(eta sqrt(n)+Q/log n). So f_i changes by O(eta/sqrt(n)+Q/(n log n)), and the total error over the central region is O(K eta)+o(1). Within a piece q_i is (1+o(1)) times constant because the sieve is fixed there and log varies negligibly. We have reduced to unweighted candidate residues, for which H P tends to infinity under M=o(sigma/log log n). Moduli M<n^0.49 already follow from the earlier period-pairing bound. Let n go to infinity, then eta to zero for fixed K, then K to infinity.

## Obstruction above the cutoff

The same central region contains only O(K sigma P+Q) eligible sites: apply the exact periodic unit count per sieve block, not the integer length of the interval. If M/(sigma P) tends to infinity, the uniformly chosen odd residue hits the image of these sites with probability o(1) for each fixed K. The actual endpoint hits it with probability at least 1−O(exp(−cK²)). Send K to infinity. The factor log log n in the threshold comes from the candidate sieve density, not from the standard deviation of the retained order statistic.
