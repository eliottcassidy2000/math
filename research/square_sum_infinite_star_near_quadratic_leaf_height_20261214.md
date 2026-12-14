# One infinite square-sum star with near-quadratic leaf heights

**Proved for a single fixed center C with 2C nonsquare.** There is an infinite induced subdivided star with center C and with a natural-density-one set of port roots t. Its leaf at t can be chosen at height
```
O_C(t²(log t)²(log log t)²).
```
More generally replace log log t by a positive slowly varying factor g(t) tending to infinity with g(√t) comparable to g(t), take gaps comparable to t log t · g(t), and lose at most O_C(M/g(M)) further roots through M (for these estimates assume g(t)=t^{o(1)}, and monotone eventually). This describes a single infinite embedding and compares leaf heights with their own roots. It neither improves the sharp finite leading coefficient 1 nor obtains it simultaneously in one fixed embedding. The multi-center construction has a different cross-center factorization; no multi-center leaf bound is claimed here.

The [density-one theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) supplies the independent port bank. The [infinite private-leaf guard](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md) supplies a fixed prime P and nonzero h₀ modulo P such that D=2C, D+h₀², D+2h₀² are nonsquares. We reuse its prime gap factor: with h≡0 mod P if P∤t and h≡h₀ otherwise, p=2t+h is in a unit progression modulo P. The new input is an average divisor bound for h over prime p, uniform in the moving root t. This removes the need for huge or geometrically chosen gaps. Compare the [polynomial-gap construction](https://github.com/eliottcassidy2000/math/blob/d9095fbe52cdbbe13340122466d42859eed297d4/research/square_sum_infinite_star_common_root_cubic_gap_20261214.md) for prescribed center families.

## A uniformly low-divisor gap in an ordinary prime interval

Put H=t log t · g(t). The prime number theorem in the fixed progression for p gives ≫_P H/log H choices with H≤p−2t≤2H. We claim
```
Σ_{H≤p−2t≤2H, p prime} τ(p−2t) ≪ H
```
uniformly for positive t with H>2t and H sufficiently large. Indeed τ(n)≤2Σ_{d≤√(2H),d|n}1 on the band. If gcd(d,2t)>1, the progression p≡2t (mod d) has no primes p>2t: a prime dividing the common gcd would have to equal p. Otherwise [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) bounds its count in this interval of length H by O(H/(φ(d)log H)), since d≤√(2H); use the trivial bound for d=1 or the prime upper estimate in that case. Finally Σ_{d≤Y}1/φ(d)≪log(2Y), by n/φ(n)=Σ_{e|n}μ²(e)/φ(e) and the convergence of Σ_e μ²(e)/(eφ(e)). This proves the claim. The estimate includes the desired progression, so a permitted h with τ(h)≪_C log H exists for each sufficiently large t. No assertion about prime pairs is needed.

## The dynamic deletion charge stays below density one

Read the density-one bank in increasing order and skip already forbidden roots. For each retained sufficiently large t choose such a gap and put L=C+hp. The same residue tests as before exclude every center–leaf and leaf–leaf square sum, and equality of a leaf with a port. Two leaves at distinct roots cannot coincide: p>h makes p the unique largest prime factor of L−C, so L determines p and h, then t=(p−h)/2.

If a port w is adjacent to L, then hp=(z−w)(z+w). The smaller factor g₀=z−w is <p and therefore divides h. If it is h then w=t; otherwise g₀≤h/2 and w=(hp/g₀−g₀)/2≥3h/4. Thus all unintended ports are in the future for large t, and at most τ(h)≪_C log t of them are ever forbidden. By cutoff M, a leaf at t can forbid a root only if t log t · g(t)≤4M/3. For t≥√M this implies t≪M/(log M·g(M)), by the stated comparability; the smaller t contribute O(√M log M) tests. Consequently the total number of deletions is O_C(M/g(M)), preserving natural density one. For g(t)=log log t this gives the theorem. The near-quadratic bound follows directly from h≤2H and p=h+2t.

## Finite guard check

As a hostile guard test with 24 arms each and greedy independently selected physical roots, the explicit guards (P,h₀)=(11,1),(11,2),(11,2) work at centers 3,23,287. Taking the first allowed p at gaps between H and 4H gave largest labels 189038, 189058, 189322 respectively. Checking all unordered pairs on each 49-label set gave exactly the 48 intended edges. This illustrative check only tests the prime-gap contacts and residue guard; the uniform small-divisor estimate is analytic.
