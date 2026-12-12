# One ordinary prime bank tests Dedekind RH, using only degree-one splitting counts

2026-12-12. Extends [the one-sided Dirichlet bank](https://github.com/eliottcassidy2000/math/commit/0daea86e6f3d09fde8ecc9761a7ccaacdea03e52) and [balanced unweighted thinning](https://github.com/eliottcassidy2000/math/commit/43f9191cca3bea9c1e40c3d430c7d2f31f36de5a). No zero-free theorem is asserted. It is not necessary to label every Frobenius sheet or assume Artin holomorphy.

Fix any number field K of degree d_K. For an unramified rational prime p let ν(p) be the number of prime ideals of norm p, between 0 and d_K. Use increasing unramified primes p_j, fix r=1/sqrt(2), and set

    w(p)=1−r ν(p)/d_K,   δ=1−r/d_K,
    keep p_j iff floor(sum_{i≤j} w(p_i)) > floor(sum_{i<j} w(p_i)).

This defines one fixed bank of ordinary rational primes. Let H_K(D) be the largest product of distinct retained primes with sum of ordinary line slot costs p+1 at most D. Then

    log H_K(D) ≤ δ sqrt(li^(-1)(D/δ)) + O_K((D log D)^(1/4))

for all large D iff **RH for both ζ_Q and ζ_K** holds. If K/Q is Galois, RH for ζ_K alone suffices on the right, by the Aramata–Brauer inheritance (also shown at the end). For a nonnormal field no such implication is needed or assumed. The construction only reads degree-one splitting counts. For a Galois extension those select the completely split primes; for a nonnormal field the varying partial splitting multiplicities matter.

## Ordinary slots and the integrated error

Put θ_w(x)=sum_{p≤x}w(p)log p, E(x)=θ_w(x)−δx, g(x)=x/log x, W(x)=integral_2^x E(t)g'(t)dt, and S_w(x)=sum_{p≤x}w(p)(p+1). The prime ideal theorem gives δ as the mean weight in θ_w: higher residue degrees and prime powers contribute O_K(sqrt x) in the Chebyshev sums. Stieltjes summation gives

    S_w(x)=δ li(x²)+g(x)E(x)−W(x)+sum_{p≤x}w(p)+O_K(1).

Thinning has count discrepancy <1 at each cutoff, so it changes θ_w by O(log x) and S_w by O(x), by partial summation. For the inverse baseline f(D)=δ sqrt(li^(-1)(D/δ)), f'(δ li(x²))=1/g(x), and f is concave for large arguments. Thus thinned and weighted cutoffs change the baseline by only O_K(log x), since S_w(x)∼δ li(x²). At a thinned prefix, the product of all its primes is an available candidate. Apply the claimed envelope to this candidate and use the concave tangent in the identity for S_w above; the term E cancels. This implies W(x)≤O_K(x^(3/2)/log x). Conversely, to verify an envelope it is enough to do so at prefixes with an error O(log x): beyond a fixed set of small primes, the value-to-cost ratio log p/(p+1) decreases, so the fractional optimum at any intermediate budget differs from a prefix by at most one next log p and a bounded small-prime adjustment.

## Why the upper bound detects both zeta functions

For Re s>1 put P(s)=sum_{p unramified} w(p) log p·p^(−s). In Re s>1/2 one has the meromorphic continuation

    P(s) = −ζ_Q'(s)/ζ_Q(s) + (r/d_K) ζ_K'(s)/ζ_K(s) + holomorphic.

Only first prime-ideal powers of norm p occur in this equality; omitted higher norm terms converge absolutely on compact subsets of Re s>1/2 by the p^(-2s) bound and fixed degree. The finitely many ramified rational primes cause no poles there. Set F(s)=integral_2^infinity E(x)x^(−s−1)dx. It equals P(s)/s minus δ·2^(1−s)/(s−1), so is regular at 1. At any other possible pole ρ in Re>1/2 its residue is

    [−ord_ρ ζ_Q + (r/d_K) ord_ρ ζ_K]/ρ.

Irrational r prevents cancellation unless both integer orders are zero. At a real off-line zero of ζ_K, the residue is positive because ζ_Q has no real zero in (0,1) (the alternating eta series is positive there).

For Re s>2, Fubini and g'(x)=integral_0^infinity (1−u)x^(−u)du give

    What(s) := integral_2^infinity W(x)x^(−s−1)dx
             = (1/s) integral_0^infinity (1−u) F(s+u−1)du.

Along any horizontal ray starting to the right of all poles on that ray, this identity continues analytically; the tail in u decays exponentially, and on each compact finite interval it is locally holomorphic whenever the path misses poles. At a rightmost pole ρ on a ray, as s approaches 1+ρ from the right, its residue contributes [Res_ρ(F)/s] log(1/(s−1−ρ)), plus a bounded term. In particular on the real axis this diverges positively if there is a real pole.

Now C x^(3/2)−W(x) is nonnegative eventually by the envelope. Its Mellin transform differs from C·2^(3/2−s)/(s−3/2)−What(s) by an entire cutoff adjustment. Landau's nonnegative-transform theorem puts a singularity at the real abscissa of convergence if that abscissa is finite. If ζ_K has a rightmost real off-line zero ρ, the transform is analytically regular on the real ray s>1+ρ, so its abscissa is at most 1+ρ. But as s decreases to 1+ρ it would tend to minus infinity, impossible for a nonnegative integral. Thus no real pole occurs above 3/2 in the shifted transform, and Landau now gives convergence and holomorphy on Re s>3/2. Any off-line nonreal zero of either zeta gives a rightmost pole on its horizontal ray and hence the genuine logarithmic singularity just computed, contradiction. The functional equations then give RH for both zetas.

## Converse and the error scale

Under RH for both zetas the once-integrated explicit formula gives integral_2^x E(t)dt=O_K(x^(3/2)). Indeed the formula for each Dedekind Chebyshev sum has zero terms x^(ρ+1)/(ρ(ρ+1)), absolutely summable after extracting x^(3/2); its remaining terms are O_K(x log x). Removing higher prime powers or higher norms makes an additional O_K(x^(3/2)) contribution. Integrating against g' gives W=O_K(x^(3/2)/log x). Monotonic θ_w, comparing averages on either side over length x^(3/4), also gives E=O_K(x^(3/4)). Thus S_w−δ li(x²)=O_K(x^(7/4)/log x). The second derivative of f in that range is O_K(log²x/x³), so Taylor incurs O_K(sqrt x). The linear term cancels E as before and W/g is O_K(sqrt x). This proves the upper envelope at weighted prefixes, and thinning and the fractional comparison finish it.

A Galois-specialized proof of the only inheritance used above can avoid a separate quotient assumption: for any s_0≠1 form the Heilbronn virtual character with coefficients ord_(s_0) of the irreducible Artin L-functions (meromorphic by Brauer induction). Its restriction to each cyclic subgroup is an actual character because these coefficients there are orders of Hecke L-functions, all regular at s_0. Hence its absolute value anywhere is at most its value at 1, the order of ζ_K. If ζ_K is nonzero at s_0, it vanishes identically, including the trivial-character coefficient ord_(s_0) ζ_Q. This is enough to conclude ordinary RH from Galois Dedekind RH without assuming Artin holomorphy.

