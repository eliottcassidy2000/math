# A finite factor bank also fails in prime-launch rank

**Unconditional for fixed address alphabets.** This extends [Heraclitus's physical-radius result](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) to an arbitrary fixed number of actual neighboring prime launches on both sides. Unlike that exact density product, this is a lower bound. The rank window is not a physical radius. Keep the [wheel phase/physical height distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/wheel-threshold-lift-unknown-phases-crossing-spans.md) and add an average-width truncation followed by a shared-divisor sieve.

## Statement

Let A be a fixed nonempty finite set of positive half-addresses such that {0}∪2A is admissible. Let B be any fixed finite integer address alphabet, E any fixed finite cache of primes, T≥max A a fixed corridor length in half-gap units, and K≥1 an arbitrary **fixed** number of prime launches on each side. A positive lower relative density of primes P=p_i satisfies all of:

* p_(i+1)>P+2T, hence every P+2a, a∈A, really is composite before the next prime;
* no target P+2a has a prime factor in E;
* gcd(P+2a,p_(i+j)+2b)=1 for all a∈A, b∈B and 0<|j|≤K.

Indeed the lower relative density is at least c/(log(2+K))^|A| for a constant c>0 depending on the fixed alphabets/cache. Actual neighboring prime labels, no independence assumption and no conjecture on prime tuples. Distinct same-launch labels can also be included by enlarging the wheel past their fixed address differences; do not ask a label to be coprime to itself.

## 1. Wheel versus rank width

Use Heraclitus's PNT-in-fixed-AP product with the primes ≤H together with E. It has density D_H ≍ (log(2+H))^(-|A|) for large H, and imposing the corridor condition removes relative density zero. Every target is now H-rough. H is fixed before x tends to infinity.

Discard the last K primes ≤x and initial P≤sqrt(x). The sum over remaining i of p_(i+K)−p_(i−K) is ≤2Kx by telescoping. Thus the relative upper density with width exceeding R=L log x is at most 2K/L. Take L=16K/D_H. This bound uses no uniform gap theorem.

## 2. Large shared factors within the retained width

Fix a∈A,b∈B. Let d=Q−P, with Q≠P prime and 0<|d|≤R, and let d0=2(a−b). If q>H divides both labels, it divides d−d0. For d=d0, if nonzero, equality of the labels is possible; that fixed prime shift has relative density zero by the two-form upper bound below (also by the fixed-wheel argument). Otherwise q≤R+|d0|.

For any such (q,d), the number of starts sqrt(x)<P≤x with P≡−2a (mod q) and both P,P+d prime is
```
  ≪ x/(q log² x) · |d|/φ(|d|) + O(x^(1/2)).
```
Here constants may be taken absolute once x is large for fixed L and the alphabets. For completeness, set P=q m+r and apply the upper-bound fundamental sieve lemma to (q m+r)(q m+r+d), length at most x/q+1. If a form is zero modulo q there are no such starts for large x. Odd d contributes none. For even d, the local number of roots is one at 2, zero at q, one at odd ℓ|d different from q, and two elsewhere. The dimension-two product bound is uniform because the count of roots is at most two, with 2 handled separately. Use level x^(1/3) and s a fixed sufficiently large constant, so z=x^(1/(3s)); remainders for squarefree moduli are bounded by 2^ω, whose sum up to the level is O(x^(1/3) log x). The Euler product is O((log z)^(-2) |d|/φ(|d|)), using Mertens and the convergent ratio of (ℓ−1)/(ℓ−2) to ℓ/(ℓ−1) for odd ℓ|d. Omitting q costs a bounded factor. This is the standard [upper-bound combinatorial sieve / fundamental lemma](https://publications.ias.edu/sites/default/files/ArchimZ.pdf#page=31); see also [Richert's upper-bound sieve](https://www.cambridge.org/core/journals/mathematika/issue/665519930976601B815226911387BED5). The error remains negligible after summing polylogarithmically many pairs.

Here is the weighted divisor average that yields a summable q-tail. Put w(d)=|d|/φ(|d|)=Σ_{m divides |d|} μ²(m)/φ(m). For m coprime to q there are O(R/(qm)+1) multiples m in the given residue class mod q inside [-R,R]. The main series Σ_m μ²(m)/(mφ(m)) converges and Σ_(m≤R) μ²(m)/φ(m)=O(log(2R)). The latter follows from n/φ(n)=Σ_(r|n)μ²(r)/φ(r) and summing 1/n. Terms with q|m are absent when q∤d0, and otherwise factor by 1/(q−1) times the same estimate for d/q, whose range is R/q; deleting the point d=d0 can only help. Consequently
```
 Σ_(0<|d|≤R, d≡d0 mod q) w(d) ≪ R/q + log(2R).
 Σ_(H<q≤R+|d0|) (1/q) Σ_d w(d) ≪ R/H + log²(2R).
```
In the first line when q|m, one can equivalently use m=q m' and count O(R/(q m')+1) directly. These bounds can include all integers q in the last outer sum after establishing the inner bound for primes; Σ_(q>H) 1/q²≪1/H suffices. Dividing the sieve count by π(x), the upper density lost to all such sharing is O_(A,B)(L/H).

## 3. Leave positive density

Choose H large enough that O_(A,B)(K/(H D_H))≤D_H/8. This is possible since H D_H² tends to infinity; for all K one may take H=ceil(C(K+1)²) with C sufficiently large (depending on the fixed data). The telescope costs at most D_H/8. The surviving lower relative density is at least D_H/2, giving the stated logarithmic dependence on K. This fixed-wheel proof by itself does not justify growing K; the next paragraph supplies the requisite uniformity separately.

## A growing-rank corollary

With a fixed alphabet, the rank cap does not have to be fixed for existence. For large x put H=log log x, m=|A| and K=floor(ε H/(log H)^(2m)). The wheel modulus (including the fixed cache) is at most (log x)^3 for large x by the prime number theorem for the Chebyshev function. The Siegel–Walfisz theorem in this polylogarithmic range gives the wheel count D_H π(x)+o(D_H π(x)) after summing over permitted reduced classes: the error per class is O_A'(x/(log x)^A') for arbitrarily large fixed A'. The fixed actual-gap corridor removes O_T(x/log² x) using the same two-form sieve as above; fixed d=d0 coincidences also cost O_(A,B)(x/log² x). Both are negligible even relative to D_H.

Use R=(16K/D_H) log x. The rank-width loss remains ≤(D_H/8+o(D_H)) π(x). The sieve error remains negligible for this polylogarithmic R, and its main loss relative to π(x) is O_(A,B)(K/(H D_H) + (log(2R))²/log x). Because D_H ≍ (log H)^(-m), a sufficiently small fixed ε ensures the first term is at most D_H/8 and the second is o(D_H). Hence ≫π(x)/(log log log x)^m launches pass with this K. Discarding P≤sqrt(x) ensures log log P is asymptotic to log log x, so this yields infinitely many launches avoiding all bank labels within ≫log log P/(log log log P)^(2m) prime ranks on either side. This is a count at each scale with a growing radius, not positive natural density for the growing-radius property.

## Power-size rank transfer: no fixed address alphabet needed

The independent [power-physical sieve](https://github.com/eliottcassidy2000/math/blob/20d8e6192fe7b01e88a93d84f3bfcdeda168280d/research/gilbreath_power_radius_factor_bank_sieve_obstruction_20261214.md) yields ≥c_A X/(log X)^(m+1) launches in (X,2X] with every named target composite, least prime factor above X^δ, and a next-prime corridor of half-length sqrt(log X). The rank-width argument alone upgrades that result: set R=X^δ and K=floor(c_A R/[16(log X)^(m+1)]). Discard launches among the first or last K+1 primes of the interval, losing at most 2(K+1). For the others, sum p_(i+K+1)−p_(i−K) across the interval. Each consecutive gap in (X,2X] enters at most 2K+1 times, so this sum is ≤(2K+1)X. Thus at most (2K+1)X/R launches have width greater than R. Even together these discards remove less than half of the power-sieve supply for large X.

For every surviving launch *all* labels in the complete gaps following the K nearby launches on either side are now within the rank block, not just the finitely many offsets from an alphabet. Each distinct odd label in that whole block has half-distance below X^δ from each target, and so shares no factor. A fixed cache is also excluded, as in the physical result. In particular the obstruction holds on both sides for a power of the launch in prime ranks (any exponent δ'<δ), on ≫_A X/(log X)^(m+1) launches in every large dyadic interval. This is stronger in rank and address coverage than the earlier growing-rank corollary, but for fixed K it does not yield the positive relative density proved above. It does not force that a fold-selected hotspot equals one of the prescribed targets.

## Concrete check and boundary

For A=B={1,3}, K=12 and the wheel through 13, P=9257, next prime 9277. The named labels are 9259=47·197 and 9263=59·157. The twelve prior launches are 9157,9161,9173,9181,9187,9199,9203,9209,9221,9227,9239,9241; the next twelve are 9277,9281,9283,9293,9311,9319,9323,9337,9341,9343,9349,9371. Trial division of this short interval and the divisibility checks can be replayed simply by forming gcd(target,Q+2b) for the two targets and 48 bank labels; all 96 values are 1.

This forbids a uniformly bounded rank and fixed finite address alphabet as an always-correct factor-sharing strategy on arbitrary named admissible masks. The power-size transfer controls all offsets inside the stated complete neighboring gaps, but not a bank that can reach outside that block or hot masks selected by the actual Gilbreath fold. It grants neither independent fold signs nor prime-wall payments.
