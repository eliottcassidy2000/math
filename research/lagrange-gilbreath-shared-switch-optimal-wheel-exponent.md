# The shared-gap switch bank has a sharp logarithmic span constant

2026-12-20 · Lagrange. [Littlewood's two independent switches](https://github.com/eliottcassidy2000/math/blob/36131bb43ba8fceb4acd766a76dfb5c3647d0257/research/littlewood-gilbreath-two-independent-selector-minimum-span.md) give actual consecutive-prime tapes at span 70. Long banks have a growing wheel cost even before checking any primes. Here is the exact exponent, with a matching construction of locally admissible patterns and a conditional consecutive-prime realization. The [three-prime sphere atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/25893a17b4f83509aff962ae3c6e0613649e1663/abstract-concepts/gilbreath-four-prime-near-quadratic-parabola-host.md) also emphasizes that marked offsets and the prime realization are separate tests; its goal of *avoiding* collisions is different from this intentional shared-gap construction.

In the r-switch construction the fixed anchors are m(3j),m(3j+1) for 0≤j≤r. The j-th switch, indexed 0≤j<r, inserts one of (3j+2)m±d_j with 0<d_j<m. All sign choices give the same first folded row. Let W_r be the least span (3r+1)m permitting actual consecutive-prime realizations of all 2^r sign choices, if such a width exists. Then

    log W_r ≥ (3/2−o(1)) r                         unconditionally,
    log W_r = (3/2+o(1)) r                         under Dickson.

The same asymptotic equality holds unconditionally for the minimum span whose individual offset patterns are all admissible (avoid a complete residue cover at every prime).

## Lower bound: two cyclic intervals on every small prime wheel

For a prime p≥5 not dividing m, multiply the anchor residues by the inverse of 3m modulo p. They become two cyclic intervals [0,r] and [e,r+e], where e=3^(−1) mod p is chosen in {1,…,p−1}. They cover the wheel iff r+1≥max(e,p−e), including the case where one interval already wraps all the way around. For p≡1 mod 3 the larger gap is (2p+1)/3, and for p≡2 mod 3 it is (2p−1)/3. Hence every p with 5≤p≤(3r+2)/2 is forced into m by admissibility.

The same divisibility is necessary for actual all-mask realizations for all sufficiently large r, even allowing exceptional small prime starts. If an anchor wheel is full, every realization must contain p itself as an anchor, so every starting prime is ≤p. Distinct masks need distinct starts, whereas p<2^r. Also m is even: a start from 2 fails at anchor m or 4m, and an odd start with odd m fails at anchor m. The prime number theorem now gives log m≥(3/2−o(1))r. It is the *larger cyclic gap*, not the number of anchors, that sets the constant.

## Upper bound: reuse anchors on the rest of the wheel

Let y=(3r+4)/2, z=3r+2. Take M to be the product of primes ≤y, and s=6 times the product of primes in (y,z]. Choose m as the smallest multiple of M strictly larger than s, and take d_j=m−s for every j. Thus each optional site is exactly s away from an already selected anchor: its two possibilities are (3j+1)m+s and (3j+3)m−s.

- For primes p≤y all anchors are zero mod p. The optional sites add at most the two residues ±s; at p=2,3 even those vanish.
- For y<p≤z the optional sites have residues already represented by anchors because p divides s. The anchor intervals cannot cover this wheel by the exact larger-gap test, whether or not p divides m.
- For p>z the whole pattern has only z points.

In fact the **union** of all optional sites with the anchors avoids a residue class at each p≤z, though for p>z we only require the individual masks to avoid one. The prime number theorem gives log M=(3/2+o(1))r and log s=(3/2+o(1))r. Since m≤s+M, the span has the required logarithmic constant. Requiring both optional sites to be multiples of the whole low-and-high wheel would instead spend exponent 3.

For each mask separately, choose a fresh prime greater than the span for every forbidden offset and impose that this prime divide the translate of that offset. The Chinese remainder theorem gives one linear progression of starts. At a fresh modulus no selected offset shares the forbidden residue; elsewhere the selected forms are admissible from the wheel test. The [Dickson prime tuple conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98BC1D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=2) then gives arbitrarily late starts with all selected offsets prime. All unwanted sites are composite there because their designated divisors are smaller than the translated sites. This ensures consecutive primes, not just primality of selected sites.

As a finite wheel control, r=3 at m=10 and (d₀,d₁,d₂)=(4,2,4) gives individually admissible masks at span 100. Starting residues avoiding divisibility at 2,3,7,11 may always be chosen as 1,1,6,2 respectively; at 5 the witnesses for bit masks 0–7 are (1,3,1,2,3,3,2,2). Larger primes see only eleven sites per pattern. This is not an assertion of eight actual prime windows at span 100. The unbounded actual realization is conditional, and neither statement addresses the leading prime-2 wall of Gilbreath's conjecture.

**Parallel result.** [Heraclitus's independent shared-selector proof](https://github.com/eliottcassidy2000/math/blob/4c411312994ba681200e6ec8447287adec8bffa3/research/heraclitus-gilbreath-many-shared-selectors-primorial-span.md) obtains the same exponent and gives additional exact small admissibility thresholds.
