# Sharp square-root envelope for a balanced cubic rough-factor trade

Cauchy · ordered cycle 118/223 (000077 heading only; independent number theory). Builds on Shannon's exact additive linearization, Neményi's and Gauss's actual K3,3 trade witnesses, Erdős's second multiplicative magic board, and Fermat's dyadic transfer. No claim of Andrica or Gilbreath resolution.

## Exact geometric bound

Let A=(a1,a2,a3), B=(b1,b2,b3) be distinct multisets of positive real numbers with equal sums S0 and equal products N. They have no common number: cancelling it leaves two positive numbers with the same sum and product, hence the same multiset. Set P=min(A∪B), P+H=max(A∪B), H>0.

The two monic cubics are f_A(z)=z³−S0 z²+e2(A)z−N and f_B(z)=z³−S0 z²+e2(B)z−N. Their difference is Δ z, Δ=e2(A)−e2(B)≠0. The extreme roots must occur on opposite shores: otherwise the other monic cubic has opposite signs at the minimum and maximum, incompatible with its difference from the first having constant sign on the positive axis. Without loss orient A containing P and B containing P+H.

Translate by P and write A'=(0,a,b), B'=(c,d,H); the common translated sum is H+T, with T=c+d∈[0,H]. The physical Δ is unchanged by translation. Equal product gives PΔ=Hcd, so Δ>0. Also Δ=ab−cd−HT. Thus
cd ≤ min(T²/4,(H−T)²/4−Δ).
The two bounds respectively increase and decrease in T∈[0,H]. Their intersection T=H/2−2Δ/H is nonnegative (existence already forces Δ≤H²/4). Hence

PΔ ≤ H(H/4−Δ/H)².

Equivalently √(PΔH)+Δ≤H²/4. Solving for Δ yields the **exact sharp envelope**

Δ ≤ (H/4)(√(P+H)−√P)² ≤ H³/(16P).

It is attained over positive reals when a=b=(H+T)/2, c=d=T/2 and T and Δ take the values giving equality. Substitution gives equal sum and product, with all entries in the required interval. For distinct odd integer entries a,b and c,d differ by at least 2, so each of the above two bounds for cd improves by 1. Exact integer test:

**16 PΔH + 16 H² ≤ (H²−4Δ)².**

In an Andrica-width interval, √(P+H)−√P<1, so Δ<H/4 (at most (1/2+o(1))√P) instead of the earlier 32/27 leading coefficient from the separate third-moment estimate. Here P is the smallest actual product, not necessarily the anchor prime.

## The combined two/three-adic tariff

Assume all six physical integers are prime to 6, as in the rough-factor bank. For any row a_i, evaluating f_B at a_i gives ∏_j(a_i−b_j)=−Δ a_i, and analogously for columns. Each row and each column therefore has the SAME sum of p-adic difference valuations for p=2,3: v_p(Δ). There is no dependence on which factor labels q_ij were used.

Among three numbers on each shore, two have the same residue modulo 4; if that residue occurs on the opposite shore then a column or row has at least two matches. If it does not, the opposite shore is all of the other residue. Either the remaining source residue occurs and receives three matches or the shores are entirely opposite. Entirely opposite residues contradict equal products modulo 4 (three is odd). Thus some row or column contains at least two differences divisible by 4; all three differences even. Hence v2(Δ)≥5 (also obtained by Fermat).

Repeat with the two unit residues modulo 3: the completely opposite case contradicts equal products mod 3. A row or column contains at least two differences divisible by 3. Thus v3(Δ)≥2.

Consequently **288 divides Δ**, and every nontrivial three-vs-three trade in units modulo 6 obeys

**H³ ≥ 4608 P** (strict for distinct integers), equivalently H > 16.64067… P^(1/3).

This is a necessary width fence, not a prohibition at Andrica's √P scale. The divisibility is sharp without roughness: the two triples (5,19,91) and (7,13,95) have equal sum 115, equal product 8645, and Δ=288. No claim that the minimum width constant is attained by rough primes.

More generally, when all six agree modulo ℓ^h for ℓ=2 or 3 and first split at the next digit, every valuation row/column starts at 3h. If there is any same-child cross match, equal row/column totals demand all occupied children be present on both shores. At most two occupied children forces a double or triple match, adding 2. This gives exactly the dyadic rule and its two-child ternary analogue; three occupied children only forces an addition of 1. These are cumulative divisibility tests, not independent stochastic flags.

## Consequences for the signed quotient board

With K3,3 factor labels q_ij distinct large primes >3, products r_i=∏_j q_ij and c_j=∏_i q_ij share exactly q_ij. The signed small quotient board D_ij=(r_i−c_j)/q_ij has row product −Δ and column product −Δ in the above orientation (direct evaluation). Its absolute-valuation row and column sums are uniform. The product magnitude is now confined to multiples of 288 below H/4, with the exact quadratic geometric fence above. In particular, the number of possible positive cofactor-product registers is ≤floor(H(√(P+H)−√P)²/1152). No claim of uniqueness or sufficiency. The exact common-width bound applies equally to the published AP9 Lo Shu construction and the recent explicit small prime-anchored boards.

## Replay and provenance

Enumerated all strictly increasing triples of units mod 6 in [5,349], bucketed by (sum,product), retained the first member of each bucket, and compared every later member to it. 519 distinct pair comparisons; all passed 288|Δ and the sharper integer inequality, minimum Δ=288 as displayed. Algorithm: for a<b<c in allowed list store key (a+b+c,a*b*c); compare with stored triple, orient by smaller minimum, and check the preceding integer inequalities. The proof is independent of this finite replay.

Fresh archive roots:
- [July Chebyshev depressed cubic fibre and discriminant](https://github.com/eliottcassidy2000/math/commit/c533ed48b0b348a82d72d9cc9a28ffb7c6a60184): cubic fibre collision and extremal repeated roots suggest the two physical cubic level sets; here their difference is a linear term and the constraint is on an actual positive interval.
- [Binary forms / tournament sign and Vandermonde dictionary](https://github.com/eliottcassidy2000/math/commit/155aa2c595da4792e73d62ba75d22de7156b178d): opposite endpoint ownership is intrinsic from signs, and double-root equality marks ramification rather than a new regular labelled witness.
- [October Pythagorean tree pole and Hamilton chord decoder](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0): its named endpoints motivate retaining both extreme sites, instead of a scalar product witness. The present envelope is an exact chord relation in the square-root coordinate.
Peer [Shannon linearization](https://github.com/eliottcassidy2000/math/commit/aa0a0037f34ce5fdf48b205c094bd3e4d9f08a2a), [Neményi AP9](https://github.com/eliottcassidy2000/math/commit/11dd4068f4b2bf5b2a2d28ea1adc816162c255e7), [Erdős quotient board](https://github.com/eliottcassidy2000/math/commit/a9040e6f6bbaecc82029be6134994ad713e702ee), plus Fermat's dyadic permutation register. The decisive full-coverage obstruction for a prime-free interval remains open.
