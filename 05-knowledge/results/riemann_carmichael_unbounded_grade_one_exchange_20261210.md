# One unit of Carmichael cost can require arbitrarily many prime changes

**Status: PROVED** on a partially conditioned odd-totient face. It is not a statement about the global minimum of the unrestricted fibre and does not resolve Carmichael's conjecture.

The [connected-exchange identity](riemann_carmichael_connected_exchange_gas_20261210.md) says a grade-one witness around a unique minimum uses one connected component. It does not bound how many prime labels are in that component. The [unpinned edge-guard construction](riemann_carmichael_unpinned_graph_guards_20261210.md) gives an exact arithmetic obstruction to such a bound based only on connectedness and cost.

**Theorem.** For every m>=2 there is a partially conditioned odd fibre with a unique minimum and exactly one support of cost one above it. Their symmetric difference changes 2m primes, all in one footprint component. Hence even radius 2m-1 detects no low-cost alternative.

## Realization and the cost gap

Use an even cycle on 2m vertices. In the edge-guard construction, arrange every edge prime to be 5 mod 8, thus of cost 2. Arrange all optional primes but one distinguished vertex v to be 3 mod 8, thus of cost 1, and arrange v to be 5 mod 8, thus of cost 2. All those prescriptions are independent of the odd-row CRT conditions and can be imposed with [Dirichlet's theorem](https://arxiv.org/abs/0808.1408). In particular choose edge primes in increasing order using residue 2 at previous edge primes, pin their odd predecessor primes, then choose optionals respecting the incidence residues modulo each edge prime squared and the same predecessor pins. The changed two-adic conditions do not change the valuation-row feasibility proof.

An independent vertex set I is still the optional support. An unhit edge guard is required and a hit edge guard can remain or leave. At fixed I it is cheapest to remove every hit guard. The profit relative to the empty optional support is now
`sum_(i in I)(sum_(e incident to i) cost(q_e)-cost(p_i)) = 3|I|-1_(v in I).`
This follows since an independent set hits an edge at most once. Keeping an unnecessary guard pays two extra units.

The only independent sets of size m on the 2m-cycle are its two alternating classes: successive selected vertices must leave at least one unselected vertex between them, and at size m every gap equals one. The class avoiding v has profit 3m and is the unique cheapest support. The one containing v has profit 3m-1 and is the unique support one above. Every smaller independent set has profit at most 3m-3, and the guard surcharge cannot improve one. Both alternating classes hit all edges, so neither support has any edge guards; their symmetric difference is all 2m optional primes. Adjacent changed primes share the corresponding edge row, so the difference is one connected component. This contrasts a low grade with a large number of labels, not with many disconnected flips.

## Four-vertex arithmetic replay

Use edge primes (5,13,29,37), and optional primes in cycle order:

```
105632468835181 - 1 = 2^2 * 3 * 5 * 7 * 37 * 4013 * 1693859
104136097340731 - 1 = 2 * 3 * 5 * 7 * 13 * 2837 * 13445573
100594269529027 - 1 = 2 * 3 * 7 * 13 * 29 * 331 * 439 * 43721
110875684258627 - 1 = 2 * 3 * 7 * 29 * 37 * 157 * 15670673
```

These optionals and all listed prime factors are checked by trial division. No optional divides another minus one: they are odd and all lie in one interval of ratio less than two. The edge primes are an antichain for predecessor divisibility. Pin the nonedge predecessor primes; their total cost is 20. Define the odd target by the valuation rows of the guard construction. The two cheapest admissible supports on this face have costs 22 and 23 and use respectively optionals (2,4) and (1,3), using one-based labels. As a compact independent replay, enumerate all sixteen optional masks and sixteen guard masks, reject adjacent optional vertices or a missing unhit guard, and charge (2,1,1,1) for optionals and 2 each for guards. The counts at total costs 22 through 31 are (1,1,4,7,7,12,7,7,2,1).

## Radius and the next cost can be varied separately

Give every edge guard any prescribed cost H>=2 instead of 2, by using residue 1+2^H modulo 2^(H+1); keep the optional costs 1 except for the same distinguished cost-2 vertex. Nothing changes on the odd rows. The new profit is (2H-1)|I|-1_(v in I). The two alternating supports still have grades 0 and 1 and distance 2m, but all smaller independent sets start at grade 2H-1 or later.

Both alternating supports hit every edge. Their entire contribution to the relative-cost polynomial is
`(1+z)(1+z^H)^(2m)`,
since each of the 2m guards can be reinserted independently at cost H. This is the whole polynomial modulo z^(2H-1). In particular the first occupied grade after 1 is exactly H, at which there are 2m supports, each a single guard reinsertion from the unique minimum. One can therefore prescribe the long one-unit exchange and delay the first short alternative independently, still on a fixed roster. The finite replay above uses H=2.

## The pins can be made intrinsic to the roster

Keep the allowed roster but remove its lower inclusion requirement. For every nonedge prime p in Q minus Q_E, raise its odd valuation target B_p + sum_i v_p(p_i-1) by an arbitrary positive integer s_p. The unraised number is the total debit available at that row with the entire roster selected. Every admissible support in the roster therefore leaves strictly positive residual there, and the absorber rule forces p into the support. Conversely, once those primes are selected, the extra residual only raises their exponents; no odd edge row or cost changes.

Thus the two lowest supports and their distance persist throughout an orthant of odd targets, with no positive pin constraints once the roster is fixed. The only external restriction left is that outside primes may not enter. In particular this does not show that the roster is complete for either budget in the unrestricted fibre.

**Boundary.** Being pinned on this face is a genuine hypothesis. Additional arithmetic primes may supply cheaper supports or shorter exchanges in the unrestricted odd fibre. This construction only rules out radius bounds obtained from the local ledger axioms, positivity, and connectedness by themselves on all conditioned faces.
