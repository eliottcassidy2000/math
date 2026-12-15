# All-prime and all-depth shallow moment cancellation

The [dyadic factorial chart](https://github.com/eliottcassidy2000/math/blob/e56c1725347b1f571b495233d895b88dabeb487f/research/ramanujan_roth_all_order_odd_shallow_zero_moments_factorial_chart_20261215.md) extends to every prime. Fix a unit a in Z_p, an integer depth e≥1, and k≥1. A nonempty tape of N elements of a+p^e Z_p can have its first k power sums exactly zero **iff p^(ek+v_p(k!)) divides N**. This is a local p-adic statement; integer realizations are only asserted to any fixed finite precision, and no Roth height or new admissible source multiplicity follows.

There is also a finite criterion with an arbitrary **fixed other tape** y₁,…,y_J. If N is at least the uniform seed width below, cancellation of all the combined moments through order k holds exactly when, for each j=1,…,k,

    (N+J) binom(−a/p^e,j) − Σ_i binom((y_i−a)/p^e,j) ∈ Z_p.

These are coupled congruences on the fixed tape and N. They include, but are not limited to, the earlier first-three and first-four dyadic checks.

## Uniform chart at an odd prime

Take k≥2 and m=ceil(log_p k), b=m−1. With B_l(z)=binom(z,l) use A'_j=B_(j−1), A_j(0)=0. In the basis A_j=Σ_(l=1)^j g_(j−l)B_l, the series for g is T/log(1+T). Since v_p(i+1)≤ i/(p−1), its inverse gives v_p(g_d)≥−floor(d/(p−1)) by induction. Match the target B_l sums modulo

    L_l = p^(m+floor((k−l)/(p−1))).

Choose positive multiplicities in descending order at z=k,…,1, taking c_l in 1,…,L_l to match the l-th residue; B_l(l)=1 and smaller indices cannot disturb it. Pad with zeros. The resulting A_j discrepancies are divisible by p^m.

Now shift one mark at each consecutive seed value i=1,…,k by p^m u_i and divide the changes of the A_j sums by p^m. For the term u^(h+1) the coefficient is
    
    p^(mh)/(h+1) · [T^h] binom(i+T,j−1).
    
Using binom(T,a)=(−1)^(a−1)(T/a)Π_(q=1)^(a−1)(1−T/q) and Vandermonde convolution, the bracket has valuation at least −bh. If p is odd, all h≥1 terms have valuation at least h−v_p(h+1)≥1. The linear Pascal matrix on consecutive marks has determinant 1. The value and derivative modulo p are thus the same invertible matrix. For p=2 the one quadratic contribution gives only the earlier-row addition described in the dyadic proof; that argument is unchanged. Hensel gives arbitrary requests matching the seed to this precision. The uniform seed width is
    
    C(p,k) = Σ_(l=1)^k L_l.

For k=1 directly choose one entry of the pulled-back tape to achieve the requested sum, if it is integral.

## Why the exact count pays for the seed

For no other tape, make x=a+p^e z. Vanishing of its first k moments is equivalent to asking for the binomial sums N·binom(−a/p^e,j). Each factor in the numerator is a p-adic unit after pulling out p^e, hence integrality is equivalent to p^(ek+v_p(k!))|N. It remains to compare the seed width with this count. Take e=1 for the smallest N.

For odd p, C(p,k)≤k p^(m+floor((k−1)/(p−1))). For k≥6,
    
    m+log_p k+floor((k−1)/(p−1))
      ≤ 2 ceil(log_3 k)+floor((k−1)/2) ≤ k.
    
The last bound is checked at k=6,…,9 and then at the first k in each successive ceiling block; the linear term grows faster thereafter. For k≤5 and p≥k, the cost is pk if k<p and p(2p−1) if k=p, within p^k. The only remaining odd-prime cases p=3,k=4,5 have the displayed exponent bounded by k+1 and v₃(k!)=1. The dyadic size estimate and its k=3 exception were proved in the earlier note; for e≥2 even that exception has enough space. This proves sharpness at all primes and depths. For the combined fixed-tape statement, evaluate B_j((x−a)/p^e) on the whole tape: its sum must be (N+J)B_j(−a/p^e). Subtracting the known y_i contributions gives exactly the displayed criterion, and the same chart realizes every integral packet at or above the seed width.

## Archive transfer

The [one-mark-per-residue odd-prime chart](https://github.com/eliottcassidy2000/math/blob/ba7b65bf5ea30c0939d62e6f6aa254b853bc3f13/research/roth_odd_prime_power_sum_full_residue_marked_chart_20261215.md) treats arbitrary low-order packets with a sharp marked seed width. This note instead prescribes one coset, arbitrary moment order and zero combined moments, using a sufficient descending-precision seed width before taking a sharp count for the zero tape. The [factorial chart atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c6ac23d6fade19e1135dad09d384794c5abb2daa), [cross-prime rational/Fermat split](https://github.com/eliottcassidy2000/abstract-structures/commit/89c8af4bba3888ad260d219e065756df1c96c128) and [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguish a common formula at each prime from a single common arithmetic witness.
