# The chord–disk sandwich loses a sharply priced fraction of Collatz descent words

For integer R≥2 let L_R={(i,j)≥1:i+j≤R} and D_R={(i,j)≥1:i²+j²≤R²}. The former is the staircase under the chord of length √2 R; the latter is the Ferrers ideal under the arc. For each intermediate Young board λ encode row i by the number of B's after the ith A, in a word with R letters of each kind. Let W_R count L_R⊆λ⊆D_R, and C_n be the nth Catalan number. Then
```
log(1 − W_R/C_(R−1)) = −(√2 log 2 + o(1)) √R.
```
Logs are natural. The same normalized rejection rate holds after conditioning the interior path to have its first return at the end. This is a boundary probability for Young boards, not an asymptotic for the Gauss circle discrepancy or the unrestricted Chan–Pak path spectrum.

## Exact common carrier

The first row of the full disk has R−1 cells and the last has zero. The chord already forces at least R−i in row i. Consequently every permitted word is B u A, where u is a Dyck word of semilength n=R−1 (A up and B down): at the ith A, at most i B's have appeared. In the other direction every such Dyck word satisfies the chord, with no need for a disk. Thus C_(R−1) is the exact comparison pool, not 4^R or the number of circle lattice points. Transposing the board corresponds to reversing the word and interchanging A and B.

Deleting the two wrapper letters gives an actual shortcut Collatz certificate. Write O(x)=(3x+1)/2 for A and E(x)=x/2 for B. For every Dyck word u of semilength n its formal affine map is s x+c, with s=(3/4)^n and 0≤c≤1−s. To see this, use concatenation and wrapping A v B. Affine maps with slope at most one and value at most one at x=1 are closed under concatenation. For the wrapped map, v(2)≤1+s_v≤2, so E(v(O(1)))≤1. The empty word is the base case. In particular, every actual seed x>1 realizing u descends at its end, including the full additive carry. The complete B u A word likewise descends for every actual seed x>2, since its slope is (3/4)^R and its value at 2 is at most 2.

Every fixed word of length ℓ specifies exactly one residue class mod 2^ℓ: after j prescribed parities the two lifts mod 2^(j+1) switch the next parity because the updated states differ by the odd multiplier 3^(number of A's). Thus exactly W_R classes mod 4^(R−1) certify descent via a disk-constrained interior. The outer-wrapper version gives W_R classes mod 4^R. A primitive interior gives disjoint dyadic cylinders across different first-return lengths. These are explicit descent families, not a universal first-return bound for positive Collatz.

In the direction toward Chan–Pak, each wrapped word is also the named single-hub tournament of the [chorded Young decoder](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md), with H=1+P_w(0)+P_w(2). The universal source and sink are exactly the two wrapper letters deleted on the Collatz side. We count marked boards, not distinct H values. The [common-radius obstruction](./fermat-same-radius-hub-thirteen-obstruction-and-ordered-padding-code.md) remains in force.

## Sharp loss: one of the two chord endpoints dominates

Put k_i=#B before the ith A, so the disk rejects iff i²+(R−k_i)²>R² for some i. The upper bound can be computed before conditioning a fair binary string on B u A with Dyck u. This event has probability C_(R−1)/4^R, polynomially small, so conditioning costs only O(log R) in the logarithmic estimates.

For 0<δ<1/4, suppose a violating cell has i≤δR. Since k_i≥1, necessarily i>√(2R−1). Also k_i<R−√(R²−i²)≤δ i. The prefix ending at that A has i A's and at most δ i B's. The probability of a fixed such count is at most 2^(−i(1−H₂(δ))), with H₂ the binary entropy (use k_i/(i+k_i)≤δ). There are polynomially many i,k_i. A violating cell with j≤δR is handled by transposition and the same conditioned count. Otherwise both cell coordinates are at least δR and outside the disk. The minimum of x+y on the normalized closed outside-disk region with x,y≥δ is 1+η_δ for some η_δ>0, because equality at 1 on the closure of the outside region requires an axis endpoint. The cell implies i−k_i≥i+j−R≥η_δ R, a fair-walk prefix deviation whose probability is O(R exp(−c_δ R)), by the exponential binomial bound. Let R→∞ then δ→0 to obtain the upper log constant.

For the lower bound take the smallest i with i²>2R−1. Every interior starting A^i gives the violating cell (i,R−1). The number of Dyck completions of this prefix is exactly (i+1)/(n+1)·binom(2n−i,n), by reflection. Its proportion in the Catalan pool is (i+1)·(n)_i/(2n)_i, where the factorials fall. Its logarithm is −i log 2+O(log R), as i=√(2R)+O(1). This proves sharpness. For first-return conditioning, transposition still preserves the pool, C_(R−2) replaces C_(R−1), and deleting the primitive pair leaves the same ballot lower bound with n−1 and i−1. Both log constants are unchanged.

## Endpoint asymptotic, including the oscillating integer cutoff

The next term in fact follows from the same argument. Put i_*=⌊√(2R−1)⌋+1. In the near-first-endpoint sector, all violations with k_i=1 are exactly the single event that u starts A^i_*. For k_i≥2, monotonicity of 2Rk−k² on 0≤k≤R forces i>√(4R−4). Apply the same entropy bound, with k_i≤δi, to these events and their transposes, then let δ tend to zero. The middle-cell bound is still exponentially small in R. Intersection of the two leading endpoint events forces i_* initial A's and i_* final B's in u: under the unconditional fair measure it costs 2^(−2i_*), and conditioning costs only a polynomial. Consequently
```
1 − W_R/C_n
  = 2(i_*+1)(n)_(i_*)/(2n)_(i_*)
    + O_ε(exp[−(2 log 2−ε)√R])
  ~ 2 e^(−1/2)(i_*+1) 2^(−i_*).
```
For the equivalence, expand log[(n)_i/(2n)_i]=−i log 2−i(i−1)/(4n)+O(i³/n²). Keeping the floor is essential: replacing i_* by the smooth approximation √(2R) does not give a relative asymptotic. For primitive u replace the leading term by 2i_*(n−1)_(i_*−1)/(2n−2)_(i_*−1), asymptotic to 4 e^(−1/2)i_* 2^(−i_*). This is an exact factor-two first-return surcharge at leading order.

## Any fixed number of endpoint scales, with their overlap subtracted exactly

For fixed K, define i_k=⌊√(2Rk−k²)⌋+1 for 1≤k≤K. Take R large enough that these thresholds strictly increase and that the two length-(i_K+K−1) endpoint windows are disjoint. The left bad event at level k is at most k−1 interior B's before A number i_k. If no earlier level triggered, there must be exactly k−1 such B's. Record the number a_j of A's before B number j, for 1≤j<k. The exact list is
```
a_1≤...≤a_(k−1),       j≤a_j<i_j.
```
The lower bounds are precisely the Dyck condition; the upper bounds are precisely the exclusion at the earlier levels. Let t_k count this small monotone array (t_1=1). For example t_2=i_1−1 and t_3=(i_1−1)i_2−i_1(i_1−1)/2−1 at large R.

Set d_k=i_k+k−1 and h_k=i_k−k+1. Define the ballot transfer
```
B(N,h,g)=binom(N,(N+g−h)/2)−binom(N,(N+g+h+2)/2),
```
with invalid lower indices giving zero. It counts nonnegative paths of N steps from h to g by reflection. The exact rejection probability from levels 1 through K at either end is
```
[ 2 Σ_k t_k B(2n−d_k,h_k,0)
  − Σ_(k,l) t_k t_l B(2n−d_k−d_l,h_k,h_l) ] / C_n.
```
Indeed the first sum counts the disjoint first failing levels at a single end. The second counts the overlap between the two ends: reverse-complement reads each right prefix as a Dyck prefix, its last height h_l is the entry height of the retained right suffix, and the middle is exactly a ballot transfer. There is no independence assumption. The omitted rejection probability is nonnegative and at most O_(K,ε)(exp[−(√(2(K+1)) log 2−ε)√R]) for every ε>0, by the same entropy bound with k_i≥K+1 or its transpose. As soon as K≥4, dropping the overlap can contaminate the claimed precision. This one finite ballot formula prices both the additional endpoint scales and the overlap.

## Exact replay and archival links

Row-by-row dynamic program: d_i(k)=1_{R−⌊√(R²−i²)⌋≤k≤i} Σ_{j≤k} d_(i−1)(j), starting at d_0(0)=1. Read d_R(R). A prefix sum per row takes O(R²) integer operations. For R=4,5,6,8,12,24,25 the allowed counts are 4,13,34,290,40913,299758187788,1173452312871. The rejection fraction at 64 is 0.0052625276745, at 89 is 0.0013085044852, and at 144 is 0.0001757017479; the finite ratios need not decrease at every step.

- [Earlier Catalan spine blocks](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda): the Dyck encoding now has a geometric rejection law and an affine descent interpretation.
- [Ballot caps and normalized Collatz carry](https://github.com/eliottcassidy2000/abstract-structures/commit/8e085588f6e9ae1ec64e01328bd5ceb23857df02): rather than replacing the additive terms by zero, the common fixed-height bound handles them under composition.
- [Shared-radius Gaussian factors](./gauss-circle-shared-radius-three-factor-dyadic-collision.md): integer points *on* the circle can change the tournament while hiding a dyadic report. Here we use entire Young boards *under* the circle and count which marked parity words they retain. Neither measurement substitutes for the other.
- [Gilbreath moving first-hit boundary](./gilbreath-moving-fronts-period-64-and-minimum-heights.md): conditioning on first return preserves the asymptotic above without identifying first return with arbitrary late contact.

Next exact test: compare distinct Hamilton values, not just successful inputs.
