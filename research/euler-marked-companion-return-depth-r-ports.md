# A marked companion can gain order with neither chart gaining a return

This extends the [27-seam calculation](https://github.com/eliottcassidy2000/math/blob/a3a89c86044f62012b413c860e1bf08d224bdd2f/research/cubic-parity-voronoi-companion-and-petersen-27-seam.md) from three coordinates to any number of ports and gives the exact periods at **all** higher precisions for a fixed integral lift. It uses the [four-tournament score-lattice archive](../05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) and the [marked Zsigmondy clock](./erdos-zsigmondy-63-phase-mark-realizes-s6.md).

Let r≥2, let C cycle the r coordinates, let u be the all-ones column, and write J=u uᵀ. Choose coordinates so C e_r=e_1. Set T=C+d u e_rᵀ. These are the companion coefficients (1+d,d,…,d). Let F=ker(uᵀ) and B=span(u) in the ambient module modulo M. If M divides both d² and rd, T preserves both charts and
```
T^r = I+dJ (mod M).
```
Indeed in expanding the r factors, quadratic terms vanish and the linear terms sum to dJ because C preserves u and cycles the marked input. On F the new return fixes every vector because its sum is zero; on B because the sum of u is r. This is a genuine additive obstruction: the missing return factors through the named sum coordinate, then lands on the diagonal. One cross-read (apply the return to e_1 and inspect any one coordinate) recovers d.

## Sharp period laws
For a prime p dividing r set s=v_p(d), with s≥1 for odd p and s≥2 at p=2. For **every** k≥1,
```
ord(T mod p^k) = r · p^max(0,k−s).
```
At mod p the map is C and has order r. Over the integers T^r−I=dJ+O(d²), of valuation exactly s. If U=I+p^jA and A is nonzero mod p, taking a p-th power raises the valuation exactly by one for odd p and j≥1, or for p=2 and j≥2: the linear term has strictly smaller valuation than every higher term in the binomial expansion. Taking an exponent prime to p leaves the valuation unchanged by the same argument. This proves the formula.

In the common-chart range s<k≤min(2s,s+v_p(r)), the combined chart order is exactly r (for r≥3). The displayed return fixes both, while reduction of F modulo p contains e_1−e_2 whose cyclic orbit has length r for r≥3 except when r=2, excluded here. In particular r=3,d=18,k=3 gives periods 3 and 9 at 27; the *same* companion has full order 27 at 81, but is no longer a common-chart rule there. This does not assert a compatible tower of common-chart operators. At r=4,d=4,M=16 the combined chart order is 4 and the full order 16; at r=5,d=50,M=125 they are 5 and 25. The five-port example is a linear control, not a new operation on Petersen or a Fermat factor.

A source-pinned square-sum comparison: [the port bridge](../session211/square-sum-port-bridge/PROOF.md) gives p(Q_15)=p(Q_16)=p(Q_17)=1 and p(Q_23)=3. The even/odd endpoint bit for those first three is 1,0,1, because the two extensions use 9–16 and 8–17, both in the sum-25 layer. The *same* bit returns without the marked path returning. In general every odd square edge changes parity and every even square edge preserves it, so edge-parity counts cannot distinguish two crossings from none. A marked arc is needed for the path, just as the cross-read is needed for the cubic.

## Zsigmondy and the Fermat rung
The analogy concerns *which registered data sees exact period*. At exponent six for 2, the prime support of 63=3²·7 is inherited from exponents two and three, and the single prime-power board 9 has period six. Here the two retained charts each already close after r, but a higher p-adic digit delays closure of the full chart. These are two precise examples of a hidden return at extra depth, not equivalent constructions. At a Fermat rung every prime divisor q of F_n=2^(2^n)+1 already has ord_q(2)=2^(n+1) by squaring the relation 2^(2^n)≡−1 and using the fact that all proper divisors of 2^(n+1) divide 2^n. Thus fresh order is automatic even if F_n itself is prime. The requisite assertion is a **proper** witness, q<F_n; neither a period theorem nor the companion geometry supplies it.
