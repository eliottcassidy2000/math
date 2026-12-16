# The first long jet: sharp corner depth and a dual-minor check

The [short-jet theorem](https://github.com/eliottcassidy2000/math/blob/38028de4435396e2ec40e7d821f98c1992ab89a3/research/hermite-full-bank-sharp-cutoff-residue-charge.md) has a sharp cutoff k=f for r≤p. The [long-jet residue-rectangle bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/05999a6155629d31bd374167b6d7432657bf3d2e/research/hermite-long-jets-corner-digit-bound.md) is sufficient at every length. At the **first long length r=p+1** the exact uniform cutoff is:
```
p odd:  k ≥ f;
p=2:    k ≥ max(1,f−1),  for the admissible depths k≥1.
```
“Cutoff” means every bottom-left corner attains its determinantal minimum for every Fourier character and order. A tie counts as attaining the minimum. No statement for r≥p+2 is implied.

Write q=p^f, Q=q−1, n∈[r,r+Q−1], m_i=n+Qi and a=r−t as in the previous notes. Assume 1≤t≤p (the full determinant needs no comparison). The binomial corner correction is
```
c_t = Σ_(i<t,e_i<a) h_i − 1,
e_i=m_i mod p,    h_i=v_p(m_i−e_i) on the indicated columns.
```
Indeed a≤p so a falling string contains at most one multiple of p; the bottom rows include p! and the Vandermonde among t≤p consecutive i values is a unit. All h_i≤f except possibly h_i=f+1 when m_i=pq, which occurs only at t=p and n=q+p−1. For t<p we therefore have c_t≤(p−1)f−1, while at t=p only one e_i=0 contributes, giving c_t≤f. Any noninitial column choice pays at least Q extra separation powers and thus cannot beat the corner at any admissible k, since Q≥(p−1)f and Q≥f. Only the row comparison remains.

In ordinary blocks, the short-jet row argument still proves sufficiency of k≥f. Indeed the numerators for rows j≤p can save one column charge only by lowering its row to j≤e_i<a. Each saved charge costs a distinct lowered row and is at most f. The extra factorial denominator p! belongs to the bottom corner; omitting its row only increases the competing binomial valuation. In the exceptional block t=p, n=q+p−1, the corner has one charge f+1 and c_t=f. The only row replacement not settled when k≥f by a deficit of at least two is to replace row 1 with row 0. We calculate that case exactly below.

## Duality for a missing row

Take any distinct integer nodes m_0,…,m_(t−1) and let F(X)=∏(X−m_i). The vector of Newton coefficients c_j=Δ^j F(0) in the basis binom(X,j), 0≤j≤t, annihilates the t evaluation columns. Cofactors of the (t+1)×t evaluation matrix are proportional to this vector, by full rank. Thus the ratio up to sign of the binomial determinant omitting row j to the determinant omitting row 0 is c_j/c_0. This applies at *every* jet length for the t=r−1 minors, with no residue characteristic restriction. It can be computed by successive differences of t+1 values of F, rather than taking t+1 determinants.

For the exceptional block the nodes are pq−sQ, s=0,…,p−1. Exactly one node is 0 mod p; its valuation is f+1. Exactly one node is 1 mod p; its difference from 1 is (p−1)q of valuation f. Hence v(F(0))=f+1, v(F(1))=f and v(ΔF(0)/F(0))=−1. The missing-row-1 competitor gains just one binomial digit, and k≥1 pays it. This completes the upper bound k≥f for all primes.

More explicitly, for an arbitrary block of size r let F_c(X) be the monic polynomial on all its r column degrees except m_c. The largest Smith exponent of that block is
```
max_(0≤c,j<r) [(m_c−j)k + v((r−1)!)
               − v(binom(r−1,c)) − v(Δ^j F_c(0))].
```
To see it, the full binomial determinant is a unit. For fixed c the t=r−1 evaluation minor on initial rows 0,…,r−2 has valuation v(binom(r−1,c)), by taking the Vandermonde on all nodes and stripping the missing column. Normalizing the cofactor vector using its top coordinate Δ^(r−1)F_c(0)=(r−1)! gives the formula, including arbitrary shallow collisions. This reads the largest slot of each Fourier character, not just the largest slot of the entire bank.

## Sharpness and the dyadic refinement

**Odd p.** Choose n=q+p−2 and t=2; the two first degrees are q+p−2 and 2q+p−3. The bottom rows are p−1,p and their two-column correction is 2f−1. Instead choose rows p−2,p, at one unit of extra cost. At the first node row p−2 is a unit; at the second node it has valuation f. Both row-p entries have valuation f−1. The term of valuation f−1 is therefore unique and the correction drops to f−1. This competitor gains f digits at the cost of one step, so below f the corner fails, and at f these minors tie.

**p=2, r=3.** For t=1 the bottom entry correction is v(binom(n,2))≤f−1. For t=2 write m=n+Q. The bottom correction is v(nm)−1, at most f−1 except at n=q+1, where m=2q and the correction is f. In this last case rows (0,2) cost one step and the binomial determinant has valuation v(n+(Q−1)/2)=f−1, so it gains only one digit. Rows (0,1) cost two steps and gain f digits. For f≥2 both gains are paid at k≥f−1 (and for f=1 at k≥1). Sharpness at f≥2 follows already in the t=1 block n=q+1: row 1 is a binomial unit while row 2 has valuation f−1, with one separation step between them.

An exact integer replay for the row competition at r=p+1 covered (p,f)=(2,2),(2,3),(2,4),(3,2),(3,3),(5,2),(5,3),(7,2). The cutoff is a local test on a candidate Witt representation, not a claim that this Hermite bank models the actual proof packet.

## Three archive moves

- [Apéry reflected carry audit](https://github.com/eliottcassidy2000/math/blob/main/04-computation/cm_detector_sporadic/audit_bc_20261018l/APERY_REPORT.md): calculate the normalized actual carry, not separate reduced endpoint values. Here the missing-row test is the exact divided difference of the monic annihilator.
- [1024/2047 repunit carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/decimal_2047_dual_repunit_20261208/README.md): a common scale does not determine the surviving correction. In the first dyadic long jet, the singular pair pays f in the corner but the competing middle row can remove only one digit.
- [Centered rail five-factor comparison](https://github.com/eliottcassidy2000/math/blob/c2748327a33beb7870a913027506ab1356a200a3/research/fermat-centered-rail-comparison-curve-five-elliptic-factors.md): compare the same marked polynomial under several tests. Here the polynomial is a dual annihilator and its two evaluations distinguish the exceptional omission from the ordinary residue charges.
