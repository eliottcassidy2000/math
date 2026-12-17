# Arbitrarily long nonzero divisible runs in actual consecutive-prime differences

The [constant-residue construction](https://github.com/eliottcassidy2000/math/blob/9e8216b1e99282bf77208b7ce7cd5040fe36c15c/research/gilbreath-arbitrary-depth-parity-band-gluing-and-shiu-obstruction.md) did not require a positive cell. Recent [actual-prime census](https://github.com/eliottcassidy2000/math/blob/2758ec8d8e9e03670d844b5ec20521a2bb364256/research/littlewood-gilbreath-odd-divisibility-runs-actual-primes-1e9.md) separates zero runs from a positive depth-127 example. Positivity does not restore a location-independent run bound, even if one forbids repeats.

**Theorem.** For any depth D≥0, length L≥1 and modulus Q≥1, there are infinitely many blocks of consecutive primes whose half-gap array, at every depth 0 through D, has at least L consecutive entries that are **positive, strictly increasing and all divisible by Q**. The same finite block of half-gap values recurs infinitely often. Further, for any finite collection of primes one can insist that their valuations are strictly increasing along these rows, starting above any prescribed lower bound. These are interior rows, not the leading entries of the array starting at prime 2.

## Proof

Choose m=D+L+1 and k large enough for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/abs/1311.7003). Its conclusion gives a fixed m-element subset of any sufficiently large admissible offset tuple that occurs, after translation by infinitely many integers, as m consecutive primes. Build the k offsets as h_j=C B^j, j=1,…,k. Take C divisible by 2Q and every prime at most k, and choose an integer B>2(D+2), allowing B to be divisible by any additional primes being marked. For a prime no larger than k all offsets coincide mod that prime; for a prime larger than k the k offsets cannot exhaust its residues. The tuple is admissible and Theorem 1 applies with slope 1.

Write the selected primes as P_i=n+C B^(j_i), where j_i is strictly increasing. Let Δ be ordinary forward difference. For 1≤r≤D+2 (whenever the window exists), the last term of Δ^r P_i has positive coefficient 1. Since all earlier exponential terms are smaller by at least the successive geometric factors B^(-1),…,B^(-r), their combined absolute size relative to the last term is at most

    Σ_(a=1)^r binom(r,a) B^(-a) = (1+1/B)^r−1 < 1.

So every such signed difference is strictly positive, and the constant n cancels. The base half-gaps are Δ P_i/2. By induction, on this triangle every absolute difference equals the positive signed difference, so at depth d its entries are Δ^(d+1) P_i/2. Every entry is divisible by Q, and successive entries strictly increase because Δ^(d+2) P_i is positive whenever present. Depth D has m−1−D=L entries.

If an auxiliary prime ℓ divides B, then the *first* exponential term, with coefficient (−1)^r, determines the exact valuation:

    ord_ℓ(Δ^r P_i/2) = ord_ℓ(C/2) + j_i ord_ℓ(B).

Indeed after factoring out (C/2)B^(j_i), all later terms vanish mod ℓ. This also makes every distinct start have a different valuation, simultaneously throughout the allowed depths. Choosing C supplies arbitrary lower bounds. The selected fixed index tuple means all displayed half-gaps and their differences recur.

**Scope.** The offsets, and hence the finite absolute width, are allowed to grow with D,L,Q. This refutes location-free bounds excluding long *positive* even runs, or long runs divisible by a fixed odd prime even when every entry is positive and unequal to its neighbors. It neither controls prime-size-dependent run bounds nor gives odd-parity run lower bounds. It has no implication for the leading Gilbreath column or a Cramér-scale estimate for all prime gaps.

## Independent directions at different primes

The real and local orders can be decoupled. Fix any ratio R>1. At each of finitely many auxiliary primes ℓ independently ask for the valuation along a row to increase or decrease. Replace the geometric offsets by

    h_j = C (M B^j + c_j),  0 ≤ c_j < M.

Keep C as before. Set M=∏_ℓ ℓ^(k+2), and prescribe c_j ≡ ℓ^j (mod ℓ^(k+2)) at increasing primes and c_j ≡ ℓ^(k+1−j) at decreasing primes, using CRT for each j. The ratio of consecutive positive h_j is greater than B/2. Choose B so large that with T=B/2 the error (1+1/T)^(D+2)−1 is below 1/2 and T>3R. Then every signed difference on a selected window is between one half and three halves of its last offset; hence successive difference cells grow by a factor greater than R. This remains true after the common factor of 1/2 for the half-gap row. At an increasing prime, the leftmost term of the selected window has uniquely minimal valuation, and at a decreasing prime the rightmost term does. Its coefficient is ±1 in either case, so the valuation is exactly the prescribed exponent at that endpoint plus ord_ℓ(C/2), independent of possible divisibility of interior coefficients. This proves all requested local directions on the same actual-prime block, even with arbitrary strong real growth. To make the real heights decrease instead, use the negatives of these offsets in Theorem 1 and read them in increasing prime order. Adjacent absolute differences are invariant under simultaneous reversal and sign reversal of the input (after the first difference); reverse the two local direction choices in the construction to obtain the desired directions.

In particular, a run can rise very fast in ordinary size while its 2-adic valuation rises and its 3-adic valuation falls, or vice versa. Neither size nor a single observed valuation controls the other clocks. This does not prescribe a mixed-residue pattern of the actual primes.
