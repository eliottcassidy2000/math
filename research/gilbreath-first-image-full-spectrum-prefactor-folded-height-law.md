# Full first-image spectrum, counting constant, and the folded height law

Use [Weil's first-image automaton](https://github.com/eliottcassidy2000/math/blob/a52001e8e080b42a36f1f0648d2a660f7982ea44/research/weil-gilbreath-first-image-spectral-growth-all-caps.md) for a cap H and the first constant-one push. The folded state for a previous output b is r=min(b,H−b). The quotient B counts low/high choices, as in Weil's note. This is the first-image word census of the sequential edge push, not the simultaneous strip's subsequent cooling rate.

For H=2k+1 let R be the roots of 2ρ^(k+1)=1. For H=2k let R be the roots of ρ^k(1+ρ)=1. The **entire spectrum** is λ_ρ=(1−ρ)^(-1), ρ∈R, each simple. The right eigenvector is v_i=ρ^i. The left eigenvector normalized at w_0=1 is
```
odd H:  w_i=ρ^(−i)                           for 0≤i≤k;
even H: w_i=ρ^(−i) for i<k,  and w_k=ρ.
```
For the right vectors, the row-difference argument plus row zero works over the complex field. Odd roots are simple; the only nonzero candidate repeated root for the even polynomial is −k/(k+1), which cannot satisfy the polynomial. None is 1. Thus the k+1 explicitly constructed eigenvectors are a basis. For left vectors, subtract consecutive columns of B: before the even center their difference is the unit vector of the latter column, giving w_i=w_(i−1)/ρ. At the even center the last column is all ones, giving λw_k=Σw_i, or w_k=ρ^(−k)−1=ρ. The interior column relations and this last equation imply the left eigenvector relation; in the odd case use column zero (whose entries are 2,1,…,1), yielding λ=1+Σw_i. In either parity Σw_i=λρ.

Hence the number of length-n continuations starting at any folded class r has the exact expansion
```
(B^n 1)_r = Σ_(ρ in R) λ_ρ^(n+1) ρ^(r+1) / D_ρ,
D_ρ = k+1                     (odd H),
D_ρ = k+1−ρ^k                 (even H).
```
Indeed D_ρ=w·v and distinct eigenvalues make the other pairings vanish. For the positive root this gives the leading constant ρ^(r+1)λ_ρ/D_ρ, not just the growth factor. The original entrance starts at r=1. In odd caps the exact relative modulus of the second eigenvalue is (1−ρ)/|1−ρ exp(2πi/(k+1))|, tending to log(2)/sqrt((log 2)^2+4π²) as k increases.

**Bulk shape of a uniform reachable word.** Uniformly sample a first-image word of length n. At a position whose distances from both ends tend to infinity (fixed H), its folded height converges to the distribution π_r=w_r v_r/D_ρ from the positive root. One derives this directly by multiplying the left and right continuation counts and using the spectral expansion. Consequently the folded height is **exactly uniform in the bulk for odd caps**, and for even caps every class below the center has weight 1/D_ρ, while the single center has weight (1−ρ^k)/D_ρ.

This symmetry does not say actual low and high heights have equal mass. In the unfolded matrix, every low representative has the same left weight Σw_i/λ=ρ; the high representative takes the rest of its class weight. Thus in any two-member class r the conditional probability of the low height is ρ^(r+1). Summing yields low-side mass tending to 1/(2 log 2) at large H in either parity. The interval pairing is therefore an exact census quotient with a nontrivial lost orientation bit, not a uniform measure on both heights. It does not construct a prime continuation.
