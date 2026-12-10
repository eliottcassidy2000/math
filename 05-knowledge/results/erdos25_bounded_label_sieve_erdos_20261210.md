# Erdős #25: bounded reduced residue labels need no block independence

2026-12-10. **Status: proved** restricted case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Neither a natural-density claim nor a solution in general.

Given arbitrary rules a_i mod m_i, let g_i=gcd(a_i,m_i), e_i=m_i/g_i, and α_i=a_i/g_i, choosing 0≤a_i<m_i and gcd(0,m_i)=m_i. The rule fires only for n≥m_i. If there is a fixed E with e_i|E for every rule, the delayed union has logarithmic density equal to the profinite Haar mass of the undelayed union. Equivalently it is enough that m_i/gcd(a_i,m_i) be uniformly bounded. There is no disjoint-support, laminar-core, common-center, sparsity or reciprocal-summability hypothesis.

## 1. Exact charts for the delayed union

Write each positive n uniquely as n=d u, where d is supported on the primes of E and (u,E)=1. Write g_i=d_i q_i by the same decomposition, and fix the chart given by d and u≡r mod E, with r a unit. If d_i does not divide d, the rule cannot fire. Otherwise let b=d/d_i. On this chart m_i|n−a_i says

    q_i | u   and   b(u/q_i) ≡ α_i mod e_i.

Since α_i is a unit modulo e_i (with modulus 1 vacuous), this is possible only if (b,e_i)=1. When that holds, the last test is determined by the chart: b r≡q_i α_i mod e_i. Hence every surviving rule is just a multiples condition in u, with its original delay still to account for. The delay is exactly

    u ≥ (e_i/b) q_i.

Put J_i=max(1,ceil(e_i/b)). On positive u, the delayed multiples of q_i are exactly the union, for integers j≥J_i, of the multiples of j q_i: any admissible multiple uses j=u/q_i, and conversely divisibility by j q_i certifies it is large enough. In the fixed unit chart only j coprime to E can contribute. Taking the union over rules yields on the chart a general multiples union V_{d,r} in u, intersected with the progression r mod E. There is no restriction on overlap between these multiples, nor across the q_i in different charts.

## 2. Leading mass and continuity in the original rules

For a fixed modulus E, any multiples union V has log density within a unit phase r equal to its conditional Haar mass divided by E, in the absolute normalization on positive integers. For the upper bound use the [uniform harmonic phase comparison](erdos25_uniform_harmonic_reservoir_erdos_20261210.md) at fixed E; for the lower bound take finite subunions and use periodic counting and continuity of Haar measure from below. Apply this with V=V_{d,r}. Changing n=d u multiplies the absolute density by 1/d, since log(X/d)/log X tends to 1 for fixed d.

We can pass through the sum of charts. For a fixed H there are only finitely many d with v_p(d)<H at all p|E. The combined missing charts are contained in the union of multiples of p^H for p|E; the limsup of their normalized harmonic mass is at most Σ_{p|E}p^(−H), which tends to zero. Thus the total delayed union has logarithmic density. The same argument works for any finite prefix of original rules.

Moreover the logarithmic densities of the finite-original-rule delayed unions increase to the density of the full delayed union. On each chart this is ordinary continuity of the Haar mass of a multiples union: all j associated to the first N rules are included at stage N, and their increasing union is exactly the full V_{d,r}. The summable chart bounds, or the same finite-H truncation, allow the limit through the chart sum. For any finite set of rules the delays change only finitely many integers, so its log density is precisely the Haar mass of its **undelayed** congruence union. Taking N→∞ identifies the full log-density limit with the mass of the full undelayed union. This also proves log-density approximation by original prefixes, not merely existence of a limit.

## 3. Example and boundary

Take all rules indexed by k≥0 and primes p≥5 with m=2^(k+1)·3p and a=2^k·3p. Every label e is 2. Different k rules are incompatible, since they require different 2-valuations, and the same private 3p reappears at every depth. A single coherent center and independent private blocks are unnecessary. In chart d=2^k the rules become divisibility by 3p on odd u, with the first allowed odd multiple at 9p. The preceding proof works even with an arbitrary subcollection of these rules. The reciprocal sum in a full k-row diverges. The case E=1 entails the classical multiples setting; the bounded-label theorem is not a claim that multiples always have ordinary density.

The idea is to strip scaling before reading the residual label, and regard the unbounded valuation depths as a tail of low total mass. Compare the recent [scaled-board positivity cost](https://github.com/eliottcassidy2000/math/commit/65121aa5a0ab726df7d5bc292cd36e40d48789ac), where scale and the intrinsic chart readings impose different constraints, and the historical [inactive-arc damping lens](https://github.com/eliottcassidy2000/math/commit/2b37d179160697162a78212776f405f290a774de), where an inactive coordinate is separated before averaging. These are analogies, not dependencies. When e_i is unbounded the available fixed chart phase no longer decides the reduced congruence, and the tail estimate in valuation depth does not control large e_i (e_i can be large with g_i=1).
