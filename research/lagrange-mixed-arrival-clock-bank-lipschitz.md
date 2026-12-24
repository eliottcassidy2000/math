# Stable recovery from any mixed commensurable arrival-clock bank

Combining [the exact mixed-width theorem](https://github.com/eliottcassidy2000/math/commit/5d27e248aac668fbe08302440c94d37c66b602a3) with [short-shift stability for incommensurable clocks](https://github.com/eliottcassidy2000/math/commit/721943fa257d853c36486f8ea08744127bf45210) closes the strict-width stability question for arbitrary finite banks of positive periods. Within a commensurate class, the residual is first removed by a finite residue matrix; **the degree of the lcm filter, not its longest represented period**, pays the support cost. A longer common multiple is used only to build a short shift against the remaining classes.

For a class i, let P_ij=m_ij h_i, d_i=deg F_i, F_i(X)=lcm_j(1−X^(m_ij)), normalized with F_i(0)=1. Set W_i=d_i h_i and Λ=sum_i W_i. For two atomless probability laws on [0,L] with L<Λ, their line interval discrepancy is bounded by an explicit finite multiple of the maximum of their folded arc discrepancies. Thus the same holds using uniform source phase profile errors after [the one-clock arc inverse](https://github.com/eliottcassidy2000/each-problem/commit/aba25723567795c8b8b4f1371e073d4fa75e4026). No boundedness is asserted as L approaches Λ for several irrational classes. In the single-class atomless case the same estimate also holds at equality.

## Stable lcm division

Fix one rational class and write h,d,F for its data. Let U be an atomless signed measure supported on [0,L_i], and let e be the maximum discrepancy of its current folds from that class. As in [Heraclitus's two-clock incidence calculation](https://github.com/eliottcassidy2000/each-problem/commit/85a8a6731280569199f964d605774bdf72be6575), view the folded data as residue incidence rows on every test interval of (0,h). The column c_k for strip k represents the unit coordinate at residue k mod m_j for every m_j. The first d columns are independent, since a kernel polynomial of smaller degree would be divisible by F. Moreover **every later column is their linear combination**: F has nonzero leading coefficient, and applying the coefficients of X^k F to the incidence columns gives zero for every k>=0. This also follows by reducing X^k modulo F.

Choose a fixed left inverse K for the first d columns and set κ=sum absolute entries of K. If L_i<=W_i, the lift from those first d strips already recovers U, with interval norm <=κ e (the endpoints are atomless). Otherwise form λ by applying K to the vector of folded residue-strip measures on (0,h) and placing the d outputs on the first d strips. For each test set the folded vector is in the first-d-column span, so λ has exactly the same folds as U in the whole class, and interval norm <=κ e. It follows from compact lcm division that
```
     U = λ + F(τ_h) V,       supp V subset [0,L_i−W_i].
```
The quotient remains a finite signed atomless measure: the formal causal inverse of F is a locally finite sum of right translates since F(0)=1, coincides with the compact quotient by injectivity, and preserves atomlessness.

## Convert to short rotations only on remaining circles

Let m*=lcm_j m_j, H=m*h, and B(X)=(1−X^(m*))/F(X). On any remaining circle Q outside the current rational class,
```
  Δ_H Per_Q(V) = B(τ_h) Per_Q(U−λ).
```
In arc discrepancy the right-hand side costs at most ||B||_1 times the incoming Q error plus the lifted λ error, where ||B||_1 is its coefficient absolute sum. The folded λ error is bounded by (ceil(W_i/Q)+1)κ e. Now pick a short positive δ_Q=a_Q H+b_Q Q with integer coefficients for each remaining clock. This works because H/Q is irrational. With U_next=prod_Q Δ_(δ_Q) V, the error on Q is bounded by its Δ_H bound times |a_Q| times 2^(r−1), where r is the number of remaining clocks. Its support width is L_i−W_i+sum δ_Q.

Choose all the δ_Q with total cost less than Λ−L. The process must stop in a class with current width <=W_i, where the residue inverse returns the bound. Backwards, undo each short difference by its finite causal sum on the known support interval, as in the previous note. Undo F by the triangle inequality with factor ||F||_1 and add κ e for λ. This is an explicit recursive constant using only fixed matrices, finite polynomials, and finite shifts. It does not require stable differentiation of the observations.

## A concrete mixed bank

Periods 2,3,sqrt(2) have sharp width 4+sqrt(2). At L=5, use the first class with F=1+X−X³−X⁴, H=6, B=1−X+X². Its first four columns are the incidence path on two row classes mod 2 and three mod 3; every inverse row has l1 norm at most 2 by cutting the path at the corresponding edge and taking the smaller side. Hence κ<=8. Choose δ=6−4sqrt(2) with a=1. The remaining support is 1+δ<sqrt(2). If ε bounds all three folded errors, the final Q error is <=3[1+4·8]ε=99ε. Undo the short shift on width 1 with at most three terms, then undo F with factor 4 and add 8ε. Thus Δ_line <=1196 ε, a conservative explicit uniform bound at a width larger than any one clock can decode.

## Fresh archive and Plasma checks

- [Adaptive Giuga completion](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/adaptive_giuga_completion_20261014g.md): retain the unresolved product after paying an exact local condition rather than require a whole prefix already work. The lifted residue residual here is likewise separated before the next quotient; no prime-factor task is imported.
- [Split partition orders and norm ambiguity](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_partition_order_norm_ambiguity_20261211.md): the shared scalar norm hides alignment by blocks. Our strip inverse instead retains the named residue rows and gives the correct boundary alignment before applying any scalar coefficient bound.
- [Two bad orbits with a good joint tame comparison](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_artin_two_bad_orbits_joint_tame_cancellation_20261210.md): treating local orbits individually can miss an exact cancellation. Here the lcm of residue filters removes overlap within a class before comparing different periods; no Galois claim is transferred.
- [Plasma arrival profiles L780–858](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/arrival_profiles.tex#L780-L858) counts selected last-crossing reverse prefixes once before estimating scale. This is a distinct source-side use of grouping without counting overlapping records twice. The inverse result concerns noisy phase profiles only, not arithmetic descent or source convergence rates.
