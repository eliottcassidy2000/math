# Exact joint missing-residue law for switch banks

[Hadamard's tree/Hall criterion](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) tells whether every assignment is safe at a prime, and his [span-54 cube](https://github.com/eliottcassidy2000/math/commit/687fb11b9ee9e7d04cf153e3f7f6cff29b7959e8) shows a movable missing residue. The same named incidences give the **joint polynomial of how many residues are missed at each prime**, and the exact number of simultaneous CRT phases. Separate prime marginals do not generally recover either count.

Take fixed offsets and independent physical switches. A switch j selects one labelled option α from a finite nonempty set of options O_j, with probability p_j(α); the same option is used at every prime. Let R_p be the number of missed residues mod p for a finite prime set P. Form a vertex (p,r) for each residue not already hit by a fixed offset. At vertex v=(p,r), set A_(v,j) equal to the options at switch j that would hit r. More than one option can hit it.

Then the exact joint generating function is

    E ∏_(p∈P) z_p^(R_p)
     = Σ_(S⊆vertices) [∏_((p,r)∈S)(z_p−1)]
                         ∏_j [1−p_j( ⋃_(v∈S) A_(v,j) )].

Indeed each factor z_p^(R_p) is a product over candidate residues of 1+(z_p−1) times the missing-residue indicator. For a selected family S all those indicators hold iff every switch avoids its listed option union; independent physical choices now give the product. This uses independence across switches, **not** across primes.

For binary switches, discard any vertex forced hit by both options at some switch. Each remaining vertex prescribes a single avoidance choice at every switch it touches. Join two vertices by an edge if they prescribe opposite choices at one switch. Only independent sets S of this conflict graph survive. At a surviving S, charge a switch only once no matter how many vertices prescribe its same choice; for fair switches the weight is 2^(−number of touched switches). Within one prime this is the ordinary unmarked residue adjacency graph with nonloop switches, and every two unmarked neighbors cannot both be missed. Across primes, opposite reads conflict and same-direction reads reuse one paid bit. The resulting singleton-prime formula also gives exactly Var(R_p)=Σ_v w_v(1−w_v)−2Σ_{uv adjacent}w_u w_v for w_v=Pr(v missing): nonadjacent residues use disjoint switches, while adjacent ones cannot both be missing.

## Two different quantities from the same marked polynomial

For equally weighted choices the fraction of settings admissible at all primes in P equals the sum of the polynomial's coefficients with every exponent at least one. With just a finite number n of labels, taking all primes ≤n suffices for ordinary admissibility. The expected number of translations modulo Q=∏P that make every translated offset a unit is instead the mixed derivative ∏_p ∂/∂z_p at z=1, equal to E∏ R_p. By CRT the allowable starts are independently picked from the missing residue sets **after** the setting is fixed. Equivalently sum the conflict-graph formula over sets S selecting exactly one residue for each prime. Some such transversals can be incompatible even though each prime separately has a missing class. Conversely a bank can have all settings admissible with no single CRT phase shared by the entire bank.

For span 54, keeping the primes 2,3,5,7 gives exactly one phase per setting. Including 11 gives 2,2,3,3 phases for the four settings in lexicographic option order (6 or 10 at the first switch, 36 or 40 at the second). All four settings and their ten marked phases have the same first-difference row. No single phase works for all settings because the missing residue at 7 switches. These are exact finite constraints, not statements of prime occurrence.

This polynomial is an identity, not asserted to be polynomial-time evaluable for unrestricted conflict graphs. Its purpose is to retain precisely the joint choice information that a collection of scalar wheel checks or a union test discards.
