# A polylogarithmic guard bill for Erdős #25 via prime-digit branching

This combines the [guard certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/b735e4e0b662a064afbe7f9a2bea64ba548acfe9) with [Janson's lower-tail inequality](https://arxiv.org/abs/1203.1024). The improvement applies directly to coherent boards of bounded marked-overlap diversity. For arbitrary residues count **agreement cores**, a slightly stronger notion defined below. With at most D such marks at each row, an upper bank adding at most ε Haar mass has reciprocal bill O_D(log(2/ε)^D), rather than a power of 1/ε. Unrestricted #25 is not covered.

## The additional mark: surviving digits of a conflicted read

For two rows e,e′, at prime p keep the common initial digits of their two prescribed p-adic residues, limited by the smaller exponent in the two moduli. If those digits have length k_p, retain p^k_p. Their product g is the agreement core modulus, with its shared residue. It can be nontrivial even when the original rows have no common solution. List the distinct marked cores with g>1 on each row, including its self core. On a coherent board the agreement core is exactly the marked gcd.

## Replace single-path choices by independent branching

For a finite board, represent a uniform p-adic residue by a rooted p-ary tree of finite sufficient depth. Independently at every node choose one outgoing edge uniformly. A row hits if every edge of each of its prescribed paths is open. The realized paths from the roots have exactly the original CRT law. Now at each node replace that single-child choice by independent openings of its p child edges with probability 1/p. For each replacement condition on all variables outside the node. Each eligible rule now requires exactly one child (or already hits without a child), so the conditional avoidance probability goes from 1−j/p to (1−1/p)^j for some j, or stays unchanged. It cannot decrease. Thus the fully independent branching scheme upper-bounds original avoidance; it is not being interpreted as a native residue board.

Use the same packing LP as in the compatible-overlap theorem, now indexing agreement cores. Thin each row in the branching model by its own independent coin with probability m_e t_e≤1 so its hit mass is t_e. For distinct rows their required edge sets overlap exactly on their agreement core. If that core is f, their thinned joint mass is g_f t_e t_e′. The ordered neighbor sum Δ in Janson is at most
```
Σ_f g_f (Σ_{e listing f} t_e)^2 ≤ D M,     M=Σ_e t_e.
```
The effect of the thinning can only increase avoidance. Janson, or its usual thinning derivation, now gives original avoidance ≤ exp(−M/(2(D+1))). In particular when original Haar hit mass ≤1−ε, every finite packing optimum is O_D(log(1/ε)).

## Recurse with a logarithmic bill

If the hit mass is at least 1−ε, take the whole space as one guard. Otherwise LP dual rounding at 1/D and exhaustion give a global cover by marked cores of total weight S=O_D(log(2/ε)). Assign rows to a guard that they list. Dividing out that guard removes one mark per row: compatibility of each row with the guard makes the remaining shared p-adic prefixes exactly the old ones with the forced digits stripped off, whenever two quotient rows are compared. The assigned mark itself becomes modulus 1 and drops out. A rule identical to its guard needs no recursion.

For each nonempty guard request conditional accuracy δ=min(1/2, ε/(1+S)). Their combined Haar excess is at most Sδ≤ε. The reciprocal bills multiply by each guard width under the quotient, so the new total bill is bounded by S times the inductive conditional bill, plus harmless terminal guards. Here log(2/δ)=O_D(log(2/ε)). For D=1, the packing bound controls the sum of self costs by O(log(2/ε)), since self marks are the only constraints. Thus induction gives O_D(log(2/ε)^D). Each resulting guard divides its assigned original modulus and is aligned in residue, so it also covers the corresponding activated hit. This proves the stated certificate, and the usual finite-prefix approximation gives natural density.
