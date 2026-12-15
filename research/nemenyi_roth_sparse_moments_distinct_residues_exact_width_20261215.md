# Sparse moments of distinct residues: the sharp width depends on the wild order

**Theorem.** Let p be odd, s≥1, and a a p-adic unit. Let m₁,…,m_r be positive integer orders whose residues modulo p are distinct (the orders themselves may be arbitrarily large). Put b=max_i v_p(m_i), which is positive only when the zero residue is present. The positive counts N for which a packet in a+p^s Z_p can make all these power sums zero are **exactly the multiples of p^(sr+b)**. This includes r=p, with every exponent residue present.

The [tame sparse theorem](https://github.com/eliottcassidy2000/math/blob/8f2506e75f69c3d6cf4f8892261ad293c6cd7af8/research/unit-coset-tame-sparse-moment-vandermonde-obstruction.md) takes all orders below p. The present seed construction does not grow with the maximum order. The extra count factor for the one p-divisible order, and the full r=p case, use different parts of the proof.

## A normalized moment map with controlled tails

Divide inputs by a to write them as 1+p^s z. Let C be the square integer matrix
    
    C_(i,j)=binom(m_i−1,j−1),      1≤j≤r.

Its determinant is a p-adic unit: the columns have respective degrees 0,…,r−1 in the m_i, with factorials <p in their denominators. Put c=C^(-1)(1/m_i)_i. Its entries have valuation at least −b. If b>0 then c_r has valuation exactly −b: the last coordinate of C^(-1)e_i is (r−1)!/∏_(k≠i)(m_i−m_k), a unit for each i, and the unique divisible order is the only contribution of valuation −b.

Divide each requested moment equation by m_i, apply C^(-1), and rescale column j. Writing w_j=sj−v_p(j), the equations are equivalent to
    
    Σ F_j(z_i)=T_j,      T_j=−N j p^(−sj) c_j,
    F_j(z)=z^j + Σ_(l>r) [j p^(s(l−j))/l] (C^(-1)C_l)_j z^l,
    
where (C_l)_i=binom(m_i−1,l−1). Each tail coefficient has valuation at least s(l−j)+v_p(j)−v_p(l). In particular all F_j are integral: for r≤p−1 the only possible tail surviving mod p is at r=j=p−1, l=p, s=1. For r=p every tail coefficient is divisible by p². To check the latter, l=p+1 gives at least two directly; for l>p+1 use v_p(l)≤l−p−1 (and for j=p retain the extra v_p(j)=1).

## At most p−1 orders

If b>0, integrality of T_r and the exact valuation of c_r force v_p(N)≥sr+b. If b=0 use the original powers before dividing by m_i: the first r columns j=0,…,r−1 of binom(m_i,j) give a unit Vandermonde, whereas every subsequent column is divisible by p^(sr) after inserting its scale. The constant sum N is therefore divisible by that power.

Now take N=p^(sr+b). All T_j are integral. Modulo p the F_j have values z^j, except for the possible term z^p in the last coordinate, which on residue values is a scalar multiple of z. That is a triangular row change because p is odd and here r=p−1≥2. On derivatives the z^p term disappears. The r value vectors at residues 1,…,r give a unit matrix, by the power Vandermonde and the nonzero residues. Choose occupancies from 1 through p realizing the target residues. Their total is at most rp≤N (for r=1 directly; for r≥2 use N≥p²). Fill unused slots with z=0. The r marked slots at 1,…,r have the ordinary moment derivative matrix j z^(j−1) mod p, an invertible Vandermonde. Hensel gives the exact packet. The case r=1 uses the same construction with no exception, also when m₁ is divisible by p.

## All p orders: the last first-bit value is not an independent read

Here b≥1 and w_p=sp−1. Integrality first gives v_p(N)≥sp−1+b. At equality T_p is a unit, but T₁≡0 mod p since s(p−1)−1≥1. This is impossible: F_p and F₁ have identical values over F_p (z^p=z). Thus the extra digit forces v_p(N)≥sp+b.

Take N=p^(sp+b). The first p−1 targets vanish modulo p, and T_p is divisible by p. Start with counts p n_x at each residue x∈{0,…,p−1}, with 1≤n_x≤p. Choose n₁ modulo p, after the other counts, so that p Σ_x n_x x^p≡T_p mod p². Fill the rest of the N slots by zeros; the initial count is at most p³≤N. This gives a seed for the first p−1 rows mod p and the last row mod p², with one mark in each residue.

Move just these p marks by p times fresh variables. Divide changes in the first p−1 reads by p and in the last read by p². The reduced map is linear with rows j x^(j−1) for j<p and x^(p−1) for the last row. Indeed the first p−1 powers differentiate as usual, while (x+ph)^p−x^p=p² x^(p−1)h mod p³ at odd p. The p²-divisible tails vanish in these divided changes mod p. This Vandermonde is again a unit, so the prescribed exact moments lift jointly. Repeating a sharp packet gives every positive multiple in the theorem.

For example at p=3 and depth s=1, orders 1 and 3 need exactly 27 slots. Orders 1,5,9 use all three residues and need exactly 243, rather than the 81 allowed by integrality of the last normalized row alone. Repeated exponent residues are outside the theorem; they include the [ternary 9–9–27 obstruction](https://github.com/eliottcassidy2000/math/blob/fd7e0c8b3b0f218fc3f1ddf9c8926cfbf772842d/research/roth_exact_sparse_higher_moment_lattice_and_ternary_9_9_27_20261215.md) for orders 1,2,4. These are local zero-packet counts, not released Roth multiplicities or an integer height construction.

## Explicit full-residue replay and a common-power extension

For the ternary orders (1,5,9), the 243-slot seed has occupancies (231,9,3) at z=0,1,2. The target in normalized row three is −6/5, which is 6 mod 9, as supplied by this seed. Moving one entry from each residue, 14 successive three-way digit steps have exactly one joint choice each; the resulting three marks in z-coordinates are (786195,11235217,2327402). The original moments of the resulting integer packet have respective 3-adic valuations 16,16,18. The argument above, not extrapolation of this check, gives the exact p-adic lift.

For odd p, if every order is divisible by p^c and the divided orders m_i/p^c now have distinct residues, apply the theorem in depth s+c to that list. Indeed raising a unit coset to p^c is a bijection a(1+p^s Z_p)→a^(p^c)(1+p^(s+c) Z_p), by the p-adic logarithm. This gives count exponent (s+c)r+max v_p(m_i/p^c). It does not cover repeated residues that persist even after factoring their common power.
