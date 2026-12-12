# A three-phase Poisson bridge for rare ternary palette defects

December 12, 2026. Extends [Euler's weighted balanced-ring transfer](https://github.com/eliottcassidy2000/math/blob/ae0319423107c293122a168a7c76a59a1308654e/05-knowledge/results/euler_erdos151_unicyclic_exact_phase_and_weighted_spectrum_20261212.md) from the fixed-temperature Gaussian regime to a low-defect regime, resolving the locations and the retained phase as well as the counts. This is for index-three palettes on the balanced bare ternary relation ring. It is not a red-minimum result in the unbalanced ring or a proof of unrestricted Erdős #151.

Let the ring contain l planes. Each has a private direction, and the shared directions form its cycle. Give a shared two-red word weight u/l, and a private two-red word weight v/l, with all one-red words weighted one. Sample a legal palette proportionally to these weights, placing both kinds of defects at the corresponding locations i/l on the circle.

**The limiting law.** Private defects form an independent homogeneous Poisson process of intensity 2v around the circle. Before imposing closure, shared defects form a homogeneous Poisson process of intensity 4u, and at each one the current phase makes a move with transition matrix
```
                  (I+J_3)/4
```
(one-half to stay and one-quarter to each other phase). Take its initial phase uniform and condition on its final phase returning there. This bridge gives the limit of the shared defects and their phase marks. In particular the shared count is the mixture
```
 Pois(4u) with weight 1/(1+2e^(-3u));
 Pois(u)  with weight 2e^(-3u)/(1+2e^(-3u)).
```
The normalized partition sum (with the finite weights just specified) tends to
```
                       e^(2v) (e^(4u)+2e^u).
```
This is not a single Poisson law: the return condition remembers the phase even when defects are far apart.

## 1. Keep the actual paths through a shared defect

Use [the six-word reflexive hexagon](https://github.com/eliottcassidy2000/math/commit/3140382b12bedbc0701ed1fe753551e1e2d8adf4). Call the three one-red states low and the three two-red states high. Low–low neighbors of a legal relation plane must carry the same phase. The private word then has one low choice and two high choices. For adjacent low–high states there is one private choice of each type: the private state must be one of those endpoint states, since the looped hexagon has no triangle on three distinct vertices. Their adjacency matrix is C=I+P after ordering the phases, where P is the cyclic three-shift.

An isolated shared defect therefore replaces two steps of constant low phase by a low–high–low excursion. With the adjacent private words low, its phase-read matrix is
```
                     C C^t = 2I+P+P^(-1) = I+J_3.
```
A phase-preserving excursion has two distinct high marks. A phase-changing excursion has exactly one. An isolated private defect contributes two choices but does not change phase.

Fix j shared marks and h private marks with no adjacent shared marks and no private mark on a plane next to a shared mark. Their exact palette multiplicity is
```
                     2^h tr((I+J_3)^j)
                   = 2^h (4^j+2).
```
It depends only on the marks and their cyclic order, not their spacings. In that formula the trace is genuine closure, not an average over unconditioned phase assignments. For specified successive low phases replace the trace by the product of the actual marked entries of I+J_3.

## 2. The exceptional close spacings do not contribute

For fixed (j,h) there are O(l^(j+h−1)) placements with any forbidden closeness, while separated placements with a given product of spatial windows have the usual Riemann-sum asymptotics. All supports of the same sizes have a uniform exponential bound on their palette multiplicity: there are at most three initial phase choices, at most 2j transitions between types with at most two choices at each, at most j high–high contacts with an extra low-private choice, and at most h low–low contacts with an extra high-private choice. Thus there are at most 3·8^j·2^h palettes per named support. Multiplying by the weights and summing over supports gives the summable majorant 3(8u)^j(2v)^h/(j!h!). This proves tightness and allows the separated placement limit to be summed. It also proves the marked point-process statement: at fixed counts the continuous locations are independent uniform samples, the private process factors, and the shared cyclic phase assignments have weights given by the matrix-entry product above. If the seam is explicitly located, the vanishing-probability case of a defect touching the seam does not affect the limit.

Summing the trace expansion gives e^(2v) tr exp(u(I+J_3)), hence the stated partition. The conditional return probability of the unconditioned shared process is (1+2e^(-3u))/3: the normalized transition is the identity on the constants and is 1/4 on the other two phase components. Summing a Poisson(4u) number of steps multiplies the latter components by e^(-3u). Bayes' rule then gives the displayed count mixture.

## 3. A named twisted seam

One can replace periodic closure in the transfer test by a prescribed cyclic phase shift k∈F3. This is a modified interface test, not a palette on the original finite graph unless that twist is actually present. Insert P^k into the trace on the separated configurations; its nontrivial two eigenvalues sum to 2 when k=0 and to −1 otherwise. The limiting weights are consequently
```
   e^(2v) (e^(4u)+2e^u) for k=0;
   e^(2v) (e^(4u)−e^u)  for k≠0.
```
Equivalently, the unconditioned shared process has probability (1−e^(-3u))/3 of arriving at either individually specified different phase. A count-only Poisson approximation cannot recover these two nontrivial boundary tests. At u=0 they correctly have zero weight, so there is no corresponding conditional ensemble then.

Three archive draws: [the Poisson–Newton ternary walk bridge](https://github.com/eliottcassidy2000/math/blob/22ab68f15640bda181ef29bf23581a2cc0ce1bb0/01-canon/theorems/THM-2438-poisson-newton-ternary-half-and-harmonic-divisor-incidence.md) suggested separating zero jumps from nonzero steps before Poissonization; [the crossover for rare Smith defects](https://github.com/eliottcassidy2000/math/blob/84b380f968c3cc119f22f8ce9124e5f5ac4706b7/05-knowledge/results/lagrange_smith_phase_bank_semistable_crossover_20261210.md) suggested scaling defect fugacity with the number of sites; [joint Frobenius-twisted returns](https://github.com/eliottcassidy2000/math/blob/d385fec0ab33fbf41b8b39df73732200b3089cc5/05-knowledge/results/fermat_joint_frobenius_return_phase_dimension_20261212.md) suggested retaining the seam phase as a trace insertion. This is a finite-to-continuous transfer theorem for graph palettes, not a construction of an absolute shtuka.
