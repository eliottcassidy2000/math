# Actual consecutive-prime cones preserve selected valuation profiles at every displayed depth

**Unconditional, fixed translated depth.** Extend the [divisible monotone-block construction](https://github.com/eliottcassidy2000/math/blob/1d467f20361549f6d91efbf2e471a0f7c63c80b9/research/littlewood-gilbreath-arbitrary-divisible-monotone-blocks-every-fixed-depth.md). Fix a finite set S of primes (possibly including 2), visible depth d, and desired visible length L≥2. Let m=L+d+1 and choose k large enough for that m in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=2). At each p∈S prescribe any strictly increasing nonnegative integer list
```
ν_p(1) < ν_p(2) < ... < ν_p(k).
```
There are infinitely many **true consecutive-prime windows**, with one common selected subsequence j₁<...<j_m, so that the half-gap array is positive and strictly increasing at each row t=0,...,d, and every displayed cell i in every such row satisfies
```
v_p(G_t(i)) = ν_p(j_i)      (p∈S).
```
Here i starts at 1 in each row, and G_t(i) is formed from the half-gaps between the listed primes. The list is inherited at the left edge of each successive cell; its final t entries disappear after t differences. Reversing the window shape in the construction gives strictly decreasing rows and reverses each row's valuation list. The theorem selects the subsequence; this is **not** a claim of freely realizing an exact chosen list of length m.

## Admissible forms with independent prescribed valuations

Build positive integers b_j with v_p(b_j)=ν_p(j) for p∈S. Require every b_j also to be divisible by the product of the primes ≤k outside S. Set b_j as `A ∏_{p∈S}p^{ν_p(j)} u_j` where A is that product and u_j is coprime to every p∈S. Choose u_j in a CRT class so that if p is odd with ν_p(j)=0 then 1+2b_j is not divisible by p. This is possible since one forbidden nonzero residue does not exhaust an odd prime's units. For p=2 the intercept 1+2b_j is automatically odd. The allowed class contains arbitrarily large positive multipliers; choose b_(j+1)>B b_j for B>d+3.

The monic family x+1+2b_j is admissible. At any p≤k outside S the intercepts coincide. At a prime in S, all but possibly its first intercept are 1 mod p, because at most the first ν_p equals zero. Thus at most two residues are forbidden for odd p, and at most one for p=2. At any other p>k, k offsets cannot cover it. Take a common positive slope divisible by the primes of S (and by 2, if necessary); it is coprime to all the intercepts by construction. The cited theorem supplies a fixed selected list of these forms which give consecutive primes infinitely often. All half-gaps between the selected primes are b_(j_(i+1))−b_(j_i), so their valuations equal ν_p(j_i) by strict increase of the prescribed valuation list. For decreasing windows use negative intercepts −1−2b_j in the same theorem, which preserves both admissibility and coprimality and reverses the gap list.

## How the profile survives differencing

The half-gap magnitudes have successive ratios >B−1 because b_(j_(i+2))>B b_(j_(i+1)). If positive neighboring values have ratio at least R>2, their forward differences have ratios >R−1: y_(i+1)≥(R−1)x_(i+1)>(R−1)y_i. This gives the stated positivity and order through depth d. At every marked prime the two neighboring valuations in a row are strictly different, so taking their absolute difference gives exactly the smaller valuation. Thus the valuation vector copies the earlier entry, inductively proving the profile simultaneously for all p∈S. For decreasing rows use reflection, which commutes with absolute differencing; this time the later valuation is copied.

Taking ν_2(j)≥1 and ν_p(j)≥1 for every chosen odd p yields arbitrarily long all-even, positive, simultaneously odd-prime-divisible runs in the true translated arrays at **every fixed depth**, not just runs of zeros. The top prime span of a constructed family can be taken finite depending on d,L,S and the input lists, independently of how late the family repeats. It places no bound on how large the first occurrence is. In particular a uniform absolute length ceiling independent of location is impossible. The result neither refutes a length bound that grows with location or density conditions, nor says anything about the growing-depth left wall anchored at prime 2.
