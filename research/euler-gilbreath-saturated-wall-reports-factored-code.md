# Factor fault protection after the formal wall reaches its integer rank

Use the [all-order signed-tensor stabilizer](gilbreath-all-order-signed-tensor-stabilizer-and-live-run-gauge.md). For each q let P_q be the subspace of sign translations that preserve the requested wall outputs modulo 2^q for every formal sign assignment. Let P_integer be the corresponding period for exact integer outputs. Since P_integer⊂P_(q+1)⊂P_q, **equality of codimension at any two endpoints implies equality as subspaces**. In particular a rank saturation at the integer endpoint means the same linear quotient and the same protected read bank work for exact outputs, not merely the same numerical budget.

This does not say that the mod-2^q output *values* themselves determine integer output values. Two particular sign tapes may share a residue output without differing by a translation period. What transfers is the period quotient, and an arbitrary XOR bank that recovers that quotient. To decode integers, choose any representative of the recovered coset and evaluate the finite signed fold on it. By period equality the integer result is independent of that choice.

## Exact single-fault budgets at the integer endpoint

The [fixed fault-code proof](euler-gilbreath-unconditioned-query-fault-budgets.md) applies to any finite target and period subspace, independently of comparison degree. Using the reported depth-94 integer codimensions 4356 (one apex) and 4448 (whole wall), this gives:
```
Target                         no fault   one erasure   one wrong   one wrong + erasure
Depth-94 integer apex            4356         4357         4369            4370
Full depth-94 integer wall       4448         4449         4461            4462
```
Here 13 parity-check bits are necessary and sufficient for one wrong answer since 2^12−1=4095 and both r+13 are at most 2^13−1. An overall parity check gives distance four; puncturing proves the one extra bit is necessary.

## Incremental exact output bank

For increasing degrees, extend a basis of P_q^⊥ to one of P_(q+1)^⊥. The output at all earlier precisions remains reconstructible from the old portion, and the extra query count at each noiseless lift is exactly codim P_(q+1)−codim P_q. When that increment is zero, *every* earlier optimal fixed bank works at the new precision (its kernel must have been exactly P_q). For a fixed global fault budget, encode the final quotient once instead of redundantly protecting each precision layer separately; however an early-stage answer then need not be available before later queries arrive. This separates read reuse from schedule and from the attainable precision of the actual integer sign chart. No claim of actual-prime query lower bounds is made.
