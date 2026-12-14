# Many actual half-gap defects are needed to fake a short period

**Theorem (unconditional).** Fix 0<τ<1. Write b_0,...,b_(N−1) for the actual odd-prime half-gap parity word anchored at 3. For all sufficiently large N and every integer P≤N^τ, the following two counts are each
```
≫_τ log N / (log log N)^2 :
```
(1) substitutions needed to agree with any P-periodic binary template; (2) indices i<N−P with b_i≠b_(i+P). These are counts of **gap bits**, not counts of prime labels. The order of magnitude and the cutoff are not asserted sharp or effective. For dyadic P the second count is the number of nonzero parity entries at row P of the corresponding triangle; it does not measure their integer heights or prove Gilbreath.

Start from the [full Gaussian proof of one unconditional mismatch](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md), the [off-anchor fixed log-band test](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md), and the [prime-sign Hamming bound](https://github.com/eliottcassidy2000/math/blob/6a6ac5a6252b1df68c085d39a23807e1f2e4f7b8/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md). A gap defect changes a cumulative sign phase, so a sign-Hamming bound cannot be applied to the gap defects as if these were sparse sign errors. The transfer below keeps that phase and explicitly budgets a larger zero filter for shorter clean windows.

## 1. From a sparse set of gap defects to one clean phase window

Let c_i=χ_4(p_i), where p_0=3. Then c_(i+1)/c_i=(−1)^b_i. Suppose either count in the theorem is at most K, and put k=K+1.

For (1), the gap template is unchanged and the sign phase has at most K jumps. The template's first 2P gap bits differ from the actual ones in at most K places.

For (2), maintain a live P-tile, initialized to b_0,...,b_(P−1). When reading b_i for i≥P, its phase slot contains b_(i−P), so it changes **exactly** at a forward mismatch. On any interval between changes the tape is one fixed tile there. That tile differs from the initial tile at at most K slots. In the first 2P bits the repeated initial tile differs from the actual word in at most K slots, so the selected live tile repeated over those ranks differs in at most 3K slots. These are different arguments: a template edit and a forward mismatch need not affect the same later positions.

Set L=log N. Fix real powers 0<a0<a1<1 to be chosen shortly. Among the prime-log coordinates in [a0 L,a1 L], at most K events can change the gap tile or the sign phase. Assign a gap event at rank i to the right endpoint log p_(i+1). Remove those events and use the central half of the longest open component. This is a clean interval J centered at Y with half-length ≥c_0 L/k. All its prime signs agree with a fixed 2P-periodic sign template d, of the correct phase, with at most an immaterial endpoint prime removed.

For a 2P-block of d, integrate its gap bits from rank zero with the sign that gives the selected phase on J. The comparison of the first 2P gap bits made above gives at most 3K sign changes of d_i/c_i in that reference block (not 3K sign mismatches). Put α=sup Re ρ_χ over the nontrivial zeros of L(s,χ_4), choose σ>α if α<1, and take σ=1 if α=1. The [standard truncated character explicit formula](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf) and the ordinary PNT give the pointwise prefix bound S(n)=Σ_(i<n)c_i=O_σ(n^σ) (and the trivial bound for σ=1). Splitting in sign-patch intervals therefore bounds every initial sum of d in its reference block by O_σ(k P^σ). If m is its block mean, every centered sum of d over an arbitrary contiguous part of J is likewise O_σ(k P^σ), by removing whole cycles.

We only need to consider k log²(2k)≤c_* L, for a sufficiently small positive constant c_* chosen last. Then |J|≫log² L tends to infinity. If a0>τ, by the prime number theorem J contains ≫ N^a0/log N prime labels and its upper endpoint prime rank dominates its lower endpoint rank. The PNT in progressions gives mean character o(1) on that real interval (subtract the two endpoint asymptotics). Its length in prime ranks is much larger than 2P, so whole template cycles show **m=o(1)** as well. No bound on the uncentered drift is needed inside J. After partial summation the centered prime-log sum between the left endpoint of J and any point in J is O(k P^σ L).

## 2. A growing but affordable Gaussian filter

Choose a fixed nonreal zero ρ*=β+iγ of L(s,χ_4) with β≥1/2 and β>τσ, choosing σ first so that τσ<α. Such a zero exists by the definition of α and the usual zero count; when α=1 use σ=1. Fix a0,a1 so τσ/β<a0<a1<1, which also ensures a0>τ. Let η=η0/k² for a fixed sufficiently small η0. The Gaussian transform is
```
W_Y(s)=B_N(s) exp((s−ρ*)Y + ηY(s−ρ*)²).
```
Its inverse is w_Y(y)=B_N(−∂_y)[e^(−ρ*y)G_Y(y)] where G_Y is the Gaussian of variance 2ηY centered at Y with integral 1. The polynomial is normalized to B_N(ρ*)=1, and kills s=1, s=1/2 and all other zero locations within |Im s−γ|≤Ck of L(s,χ_4) and ζ(s). **Also kill the half-zeros ρ_ζ/2 in that same band.** They cannot coincide with ρ*: the zeta function has no zero on Re s=1, so their real parts are strictly below 1/2. This last bank treats the prime-square contribution by an explicit formula rather than a PNT error term, which would impose an unnecessary precision limit when the polynomial grows.

Here C is a sufficiently large fixed constant picked after η0. The [unit-strip zero count and contour estimates](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf) give degree D=O(k log(2k)). All filter roots stay at a positive fixed distance from ρ*, since ρ* is fixed and the three discrete zero sets are locally finite. Thus write B_N(ρ*+z) as a product of factors 1+z/(ρ*−r); its coefficient absolute sum is exp(O(D)). On a complex disk of radius one around a real y, Cauchy's derivative bound for G_Y gives j! times the envelope
```
(4πηY)^(-1/2) exp(C_1/(ηY) − (y−Y)²/(8ηY)).
```
Indeed the real part of the squared complex distance is at least half the real squared distance minus an absolute constant. Consequently w_Y and its first derivative each admit the common bound
```
exp( O(k log²(2k) + k²/L + log(2L)) )
             × exp(−β y − (y−Y)²/(8ηY)).
```
The exponential overhead is ≤c' L for any desired fixed c'>0 by decreasing c_* (all filter and zero parameters are fixed first).

Mellin inversion applies to the two Dirichlet sums
```
I=Σ_(n≥2) Λ(n)(χ_4(n)−m) w_Y(log n),
J_2=Σ_(n≥2) Λ(n) w_Y(2 log n).
```
Their contour integrands use −L'/L(s,χ_4)+mζ'/ζ(s) and −ζ'(2s)/ζ(2s), respectively, times W_Y(s). Shift from Re s=2 to Re s=−1/8. The poles at 1 or 1/2 are erased; neither left line crosses any trivial zero. On the new vertical line the Gaussian gives a fixed exponential saving in L when η0 is small. To see the tail bound with varying B_N, split at |Im s−γ|=Ck. In the inner band its growth is at most exp(O(k log²(2k))), from the normalized factors. Outside, the cost of those factors is O(D log(2+|Im s−γ|)) in the logarithm, whereas the Gaussian loses a constant times L (Im s−γ)²/k². For C large, half of this loss beats the bounded real-exponent gain throughout the critical strip; the remaining half absorbs the polynomial and remains summable over the zeros. For instance use log(2+t)≤O(log(2k))+O((t/k)²) for t≥Ck, and D=o(L). The usual avoiding-zero horizontal contours converge for each N. We obtain
```
I = −mult_(Lχ)(ρ*) + m·mult_ζ(ρ*) + o(1),      J_2=o(1).
```
A shared zeta zero is harmless because m=o(1); the first expression tends to a nonzero integer.

Except for the negligible prime 2, the prime-square part of I is (1−m)Σ_p log p·w_Y(2log p). Replacing this prime sum by J_2 differs only by fourth and higher original powers, and the rest of I above squares starts at cubes. At log height y their absolute total weights are O(e^(y/3)(1+y)^2). With β≥1/2 integration against the kernel forces o(1): on y≥Y/2 the positive exponent margin dominates the prescribed small c'L overhead, and for smaller y the Gaussian dominates. This exact half-zero filter avoids needing a quantitative error for the square main term of PNT.

## 3. The localized centered tape cannot supply the isolated residue

On J the centered prime measure is bounded in cumulative norm by O(k P^σ L) as in §1. Integration by parts there, including the endpoint, bounds its pairing with w_Y by a polynomial in L times
```
exp(c'L) · N^(τσ−βa0) = o(1)
```
for c' below the fixed exponent margin. Outside J the trivial prime-log cumulative bound is O(e^y(1+y)^2) for y≥0. The Gaussian kills this range too: at distance at least c_0 L/k from Y it loses a fixed positive multiple of L, which can be made as large as needed by decreasing η0. More explicitly ((y−Y)^2 k²/L) is ≥ a fixed positive multiple of L+y throughout that complement. This absorbs e^((1−β)y), all endpoint terms and the small c'L overhead. Thus the entire prime part of I is o(1), and the prime-power comparison from §2 gives I=o(1) as well. This contradiction proves both defect bounds.

The [earlier one-mismatch theorem](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md) follows as a special case, but its height-five application is still asymptotic. The new information is that the phase defects cannot be confined to a bounded number of exceptional jumps or a single repaired digit. No independence of prime residues was assumed, and there is no lower bound on integer tolls until an actual chosen path is shown to encounter these nonzero parity marks.
