# One-read marked affine receipts: small anchor with a sharp information price

25 December 2026. Follow-up to [the named spectral CRT one-read theorem](https://github.com/eliottcassidy2000/each-problem/commit/0a14b4f33e47bce4a72cb0208ebd76313e16b797) and [the marked affine projector](https://github.com/eliottcassidy2000/math/commit/0b7b4dda5f6fb25cc000a18184ad22dde16ed81f).

A large CRT *evaluation point* is unnecessary if one is allowed to tag the marked read itself. There is nevertheless an information cost in the exact numerator/denominator; an untagged scalar resolvent of a degenerate spectral block cannot distinguish arbitrary literal offsets.

## Power-of-two local peeling at the anchor zero

Suppose we are given a named bank of affine receipts M_i=[[P_i,c_i],[0,Q_i]], with P_i=3^a_i, Q_i=2^k_i, known lengths/odd counts and integers 0≤c_i≤C_i. The off-diagonal entry of (zI−M_i)^(-1) is c_i/[(z−P_i)(z−Q_i)]. At the universal integer anchor z=0 its value is c_i/(3^a_i2^k_i), with no CRT search.

Choose known nonnegative dyadic mark shifts t_i so the exponents K_i=k_i+t_i are strictly increasing, and each gap K_i−K_(i−1) is at least ceil(log_2(C_i+1)) for i≥2. Read the single scalar
    S=Σ_i 2^(−t_i) [(0I−M_i)^(-1)]_12
      =Σ_i c_i/(3^a_i 2^K_i).
Let A=max a_i and K=max K_i. Form the integer N=2^K 3^A S. Initially the final lane gives
    N ≡ c_m 3^(A−a_m) mod 2^(K_m−K_(m−1)).
All other lanes vanish modulo that power, and the multiplier is odd and invertible. The gap bound recovers c_m uniquely from the residue. Subtract the exact recovered term, divide by the next common dyadic factor, and repeat. The first lane is recovered from the final integer directly. For equal slopes (same P,Q) take fixed radix gaps, or tighter gaps adapted to each individual C_i. No large spectral query point occurs. The dyadic marks, however, are extra information; they specify which receipt each summand belongs to.

There is a symmetric ternary peeling construction using shifts of the 3-adic rates and the 2-adic units. The two primes may carry distinct subbanks provided each is recovered in a shared known exact scalar with a suitable separating tag. For arbitrary same-eigenvalue banks it is the tags rather than bare spectrum that permit recovery.

This read simultaneously retains the known spectral eigenvalues and recovers every literal intercept. If eigenvalues are unknown too, apply the same radix tariff to bounded integer encodings of each exponent pair and intercept, e.g. a mixed-radix encoding of (a_i,k_i,c_i) as one integer. That is a different read of named lattice coordinates, not a claim that those pairs can be inferred from the bare scalar resolvent at zero. 

## Lower bound: one scalar is not free

For a fixed spectral grid and arbitrary independent intercepts in {0,…,C}, there are (C+1)^m possible marked banks. At equal slope, any fixed integer weights μ_i produce one scalar offdiagonal numerator Σ μ_i c_i; if |μ_i|≤W, it has at most 2mWC+1 possible values. Injectivity requires
    2mWC+1 ≥ (C+1)^m.
Thus bounded-weight scalar evaluation at any anchor necessarily loses information once the bank grows; a separating integer mark must bear exponential magnitude (or a rational mark must pay comparable denominator bits). More generally even with nonlinear encoding, a rational scalar of numerator and denominator at most H has only O(H²) choices, so its total representation length must pay the bank's Ω(m log(C+1)) information bits. The small-anchor recipe above shifts this price into a denominator with O(Σ log(C_i+1)+max k_i + max a_i) bits for equal or freely sorted spectral depths (additional gaps only if prescribed depths force them). It does not remove that information cost.

A particularly inexpensive compression exists when the bank has extra proved structure. For the equal-slope displacement-four fresh join, c_2=c_1+4P exactly; only one intercept is independent. The unweighted sum of the two offdiagonal entries at zero is (2c_1+4P)/(PQ), so a single untagged rational read recovers both through the known affine relation. The [exponential family of synchronized joins](https://github.com/eliottcassidy2000/math/commit/cf4f6daee866dfa3af9b5b8e8805b9fbad9526f4) instead contains many different exact intercept values at the same slope; their independence budget must be assessed before assuming that such a compression works.

This is a rational/integral marked-data result, not a global shtuka comparison or a Collatz convergence argument. It complements the CRT-anchor method: avoid the huge *anchor* by placing the necessary bits in named local output weights, but do not confuse that with an unmarked scalar detecting all coincident eigenlines.
