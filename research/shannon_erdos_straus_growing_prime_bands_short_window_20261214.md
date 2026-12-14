# A growing number of disjoint prime bands beats every fixed log-log power in a near-quarter Erdős–Straus window

**Theorem.** Fix A>0 and put L=log log X. Some c_A>0 has the following property: all but
```
O_A(X exp(−exp(c_A sqrt(L log L))))
```
primes p in [X,2X] admit an Erdős–Straus solution whose smallest denominator x satisfies 0<4x−p≤(log X)^A. In particular the saving exceeds every fixed power of log log X in the exponent. This is still weaker than known *unrestricted* exceptional-set bounds and does not give an all-prime proof.

This extends the [two-auxiliary-prime matching sieve](https://github.com/eliottcassidy2000/math/commit/49e54a6343dfe97812fcd66f761cf5fb0397af49), in the framework of [Trybushnyi Sections 2–3](https://arxiv.org/html/2611.14167v1#S2). The special feature here is that in the two-copy graph every auxiliary prime is used at most twice, so a definite fraction of new events must still buy fresh primes even if there are cycles.

## Arithmetic and mass

Retain M=(log X)^A, H=(log X)^(A/2), S=floor((log X)^δ) for 0<δ<min(1/2,A/16), and the cells r_0 modulo B=4 lcm(1,…,S), as in the two-band proof. Let h=floor(α sqrt(L/log L)), where α>0 is a sufficiently small constant depending on A. Partition the interval [L/4,L/2] into h equal bands in log log q. In every band the reciprocal-prime mass is ≍L/h, with absolute constants. All q exceed M. Let Q_* = exp((log X)^(1/2)), an upper bound on these primes.

An event in row m consists of a tuple of h distinct primes q_i, one in each band, for which Q=∏q_i≡−t/s mod m for a retained coprime pair s,t≤S. It imposes p≡−m mod every q_i. Exactly as before, sQ and t divide x=(p+m)/4, and the actual divisor E=x sQ/t of x² satisfies E≡−x mod m and gives the decomposition. At fixed m and prime tuple the fraction is unique, since H>2S². A shared prime forces all compatible events to use the same row. The weight of an event is ∏q_i^(-1) in the independent CRT model.

Fix m,s,t and arbitrary primes in the first h−1 bands. Uniform Siegel–Walfisz in the last band gives reciprocal-prime weight ≍ L/(h φ(m)) in the required residue class. Indeed the lower endpoint of every band is at least exp((log X)^(1/4)), and m≤(log X)^A. The error after partial summation is smaller than every negative power of log X, uniformly in the modulus, the target residue, and the band. Sum the first h−1 primes, then sum the coprime pairs and the harmonic row progressions as in the two-band proof. The unpruned mass is at least
```
c_A L³ (c L/h)^h
```
for an absolute c>0 and large X, uniformly in the coprime cell. Its logarithm is (α/2+o(1)) sqrt(L log L). Trim edges individually to total mass μ just above K=exp(β sqrt(L log L)), where β=α/8; each edge has weight <1. Take k=ceil(20μ) as the truncation depth. The rounding bound per cell is (1+#events)^(2k), with #events≤M Q_*^h, and is X^o(1), since h k=e^o(L) and log Q_*=e^(L/2). Also B≤4S^S=X^o(1).

## Conditional growth with some shared primes

Fix one row m, and any nonempty proper subset of the h primes of an event. Of the fresh primes, choose all but one freely and use the remaining band for one of at most S² admissible residue classes modulo m. The total weight in the fresh primes is bounded uniformly by
```
Δ = O(L^h S² H^(−3/4)) ≤ exp(−κ_A L)
```
for a fixed κ_A>0 and large X. This uses φ(m)≫m^(3/4), Siegel–Walfisz, and h log L=o(L). When no prime is fresh, there is at most one event for the prescribed row and primes. The sum of weights of events incident to a specified prime q is ≤ M Δ/q, by fixing that prime, then applying the same bound to the other h−1 bands in each row.

## Two-copy polymers at bounded size

Use the square of the signed matching sum, with matchings disjoint on their prime sets in each copy, as before. Define the two-variable CRT partition Z(y,z) by allowing only connected components with at most 2k colored events. This retains every coefficient of bidegree ≤(k,k), since its total event count is at most 2k; the formal coefficients are nonnegative. A doubled event uses every prime in both copies, so is isolated. Group it with the single-copy possibilities on the same support; base activity is (y+z+yz) times the event weight. All other components contain v≥2 distinct events in one row, one per colored hyperedge. Each prime appears at most twice. Thus the union contains at least hv/2 distinct primes.

For a fixed abstract component, choose a root hyperedge and explore along a spanning tree in its incidence overlap graph. Each event after the root has a shared prime. At least v/6 events have a fresh prime: for v≥3 this follows from hv/2−h fresh primes in total, with at most h per step, and v=2 has a fresh prime because the events are distinct. A step with a fresh prime gains Δ; one with no fresh prime contributes at most 1. The number of abstract rooted colored shapes with v events and h prescribed band slots per event is at most (C hv)^(C hv): degree at most two at a prime means the slot identifications are a partial matching on the hv slots, and one can overcount order and color as well. This bound does not count actual prime choices; those are summed by conditional growth. Evaluation factors at y,z∈{−1,2} and an extra exponential weight in support size cost at most exp(O(hv)).

Consequently the support-weighted absolute activity of non-isolated v-event polymers is bounded by
```
μ · exp(C₀ h v log(C₀ h v)) · Δ^(v/6).
```
The same bound incident to a specific prime has MΔ/q in place of μ, rooting at an edge through that prime. Since v≤2k, we have h log(C₀ h·2k)≤(αβ+o(1))L; choose α small enough that C₀αβ<κ_A/12. The component sums then decay geometrically in v, with total non-isolated activity o(μ) and total activity incident to one prime o(1), also after a fixed exponential support weight. More precisely the uniform incident bound is O(e^(O(h))MΔ/min q)=o(1). Apply the same real Dobrushin estimate as in the two-band proof, taking c(P)=2|w(P)| exp(|support P|). Its incompatibility sum is o(1) times |support P|. Therefore log Z(−1,−1)≤−μ+o(μ) and log Z(2,2)≤8μ+o(μ), with the leading terms from the isolated events.

Positivity of the formal coefficients bounds the omitted signed tail of the matching square by 2^(−k)Z(2,2). On integers with no event the signed matching sum equals 1, so the cell contributes O(X/B·exp(−μ/2)) plus its CRT rounding error. Summing cells establishes the theorem after slightly decreasing β. Every p in the target interval belongs to a coprime cell unless it uses the residual-one solution.

The growing rank h costs a shape factor, not an assumption that multi-prime events are independent. Truncating on the component size and counting fresh prime purchases are both needed to turn that cost into a controlled loss.
