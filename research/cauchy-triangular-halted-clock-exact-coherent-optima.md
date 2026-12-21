# Halting changes the spacing of coherent exact optima

For the halted triangular group with fixed odd prime rotation order p ≥ 5, there **are** arbitrarily deep chains of exact pointwise minimum finite models with bounded successive depth ratios, using quotient maps that preserve both marks. Every such chain is eventually supported on the single class L ≡ p+4 mod 2p. The sharp limiting depth expansion per strict transition is p+1. This contrasts with the [nonhalting balanced-diagonal theorem](https://github.com/eliottcassidy2000/math/blob/4d4d4855c4dd2ad387ab82defed91b48e69a04e9/research/cauchy-triangular-halting-clock-coherence-forces-balanced-diagonal.md), where a bounded-ratio coherent chain cannot attain exact optima.

## Necessity

Use [the halted order formula and marked quotient reduction](https://github.com/eliottcassidy2000/math/blob/bc8d30bd47773ffbf6181c80af0c128756bf21c1/research/hadamard-triangular-halting-branch-exact-finite-model-order.md); all statements here are eventual, so the small exceptions are not involved. The dihedral factor is fixed. At depth L, write the ideal generator as α=h+yζ after rotation by a unit to one designated side, with 0≤y≤h; its signed imbalance is h−2y. Pointwise minimizers have h=L+O(1) and |h−2y|≤3. The marked quotient imposes ideal containment. In a bounded-ratio chain, α'/α is an Eisenstein integer whose imaginary part tends to zero, since α/h→1+ζ/2 and h'/h is bounded. Thus eventually it is a positive rational integer. Consequently y/h stays constant from some stage onward. The limit requires y/h=1/2 exactly, and the imbalance is zero. The same reasoning works for any chain with halted optimal leading order (9p/2)L²(1+o(1)), using h≥L−5 and the norm expression to get h/L→1 and y/h→1/2.

In the exact formula, zero imbalance occurs only in the branch h=L−3 with L odd and p | (L−4); this is one residue class, L ≡ p+4 mod 2p. Then h is even and h ≡ 1 mod p. A compatible deeper optimum with bounded-ratio eventual balance has h'=qh, with q>1 and q≡1 mod p. The least possible multiplier is p+1.

## Sharp construction and exact local price

Start at any sufficiently large even h ≡ 1 mod p, and multiply h by p+1 at each transition. The corresponding depths are L=h+3. All ideals are nested, the order is the exact minimum at every depth, and L'=(p+1)L−3p, so the ratio tends to p+1. This gives a bounded-ratio geometric ladder instead of the [cubic first-refinement scale in the nonhalting branch](https://github.com/eliottcassidy2000/math/blob/eb85b33518ce8fab0ad6ef10f73837faa1117d34/research/weil-triangular-optimal-marked-refinement-exact-cubic.md).

At any sufficiently large depth, the smallest balanced h is the least even integer ≥L−3, with two added if that integer is divisible by p. Indeed, the first extra relation for balanced h is h+4 when p does not divide h, and h+2 when it does. The earlier four-letter median and two-letter seam give these upper bounds. Six or more b letters cost h+6 or more. With two b letters the non-short associates cost at least 3h/2+2, and with zero b letters the first ideal point on the integer axis is 3h/2. Nonunit multiples have hexagonal norm at least 3h/2. These cannot beat h+4 for large h.

Writing b for this least balanced height, and (h,δ) for the pointwise optimizer, the exact order premium is (3p/2)[3(b²−h²)−δ²]. Its linear coefficient is 9p(b−h). For s=L−5 modulo p, the table of b−h is:
    
    L even: s=p−1 -> 1; s=0,1 -> 2; s=p−3 -> 5; otherwise -> 3.
    L odd:  s=p−1 -> 0; s=0,1 -> 1; s=p−2 -> 4; otherwise -> 2.

Each zero or nonzero cost in this table can be attained along a nested balanced sequence within its class: multiply b by p+1 to preserve b modulo p and its even parity, holding the relevant difference L−b fixed. For a fixed p and that class, the local minimum among balanced models is thereby attained at every rung. Coherence produces a different readout of p from [plateau spacings](https://github.com/eliottcassidy2000/math/blob/198280cf96076cdc4594a7e14baf957ff3463066/research/euler-triangular-halting-branch-model-plateau-clock.md): it uses maps between actual marked models, not pooled comparisons of their orders. Neither readout computes halting from a finite group table.

## Archive draws

- [Torus-knot and flip-torus audit](https://github.com/eliottcassidy2000/math/blob/942626a6e494611d6d377cd4c35cd3ef90e1fc9d/05-knowledge/results/session171_knots_information_20261103/knots/AUDIT.md): winding and the source markings survive a specified lift; unrelated quotient sizes cannot infer it. Here the marked containment detects the required integer multiplier.
- [Aliquot fixed-point carrier](https://github.com/eliottcassidy2000/math/commit/c310115144b41fb18824eafb1bf69e9925a516e2): preserve the named carrier under the move. The fixed point here is specifically the nonzero residue 1 under multiplication, not an equality of divisor sums; a multiplier divisible by p cannot restore it.
- [Habiro sparse scalar pruning](https://github.com/eliottcassidy2000/math/blob/524b6ba698baf07c95ea4c505403e9047b743122/05-knowledge/results/fermat_absolute_shtuka_habiro_sparse_pruning_20261210.md) removes bad indices at the cost of entire orbit coherence. Here the exact congruence restriction *does* retain an infinite multiplication orbit. This is a finite marked-model comparison, not a Habiro descent result.
