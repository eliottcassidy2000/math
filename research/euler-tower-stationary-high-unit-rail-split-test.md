# A fixed extension class can force an unbounded nonsplit lift

In the [stationary cyclic-kernel reduction](automorphism-tower-stationary-central-kernel-cohomology-budget.md), a high unit can fix the extension class without lifting with its original order. This distinction can be computed exactly for cyclic outer control.

Fix odd p, outer quotient C_(p^a), and marked kernel C_(p^r) with r≥2a≥2. Present the extension Q by commuting generators z,x, with z of order p^r, x mapping to the generator of the quotient, and x^(p^a)=z^k. The class is k mod p^a. Let u=1+p^a be the high unit on the kernel and put s=min(a,v_p(k)), including s=a when k=0 modulo p^a.

Every quotient-fixing lift of u has order exactly p^(r−s). In particular the extension over the high-unit subgroup <u> splits *if and only if k=0 mod p^a*. If the class is primitive, the high unit has order p^(r−a) but every lift has order p^r. The loss between the two orders is a fixed a digits at every depth, not an artifact of choosing the lift.

Proof. A lift sends z to z^u and x to x z^d. The relation gives p^a d=(u−1)k mod p^r, so d≡k mod p^(r−a), and all such d define invertible maps (they are invertible on kernel and quotient). By the odd-prime binomial valuation, u has order L=p^(r−a) and the geometric sum 1+u+⋯+u^(L−1) has valuation r−a. The L-th power fixes z and shifts x by this sum times d. Since r−a≥a, the resulting shift has order p^(a−s): if s<a then every d has valuation s, and if s=a the shift vanishes. The order of the lift is therefore L·p^(a−s), as stated. A section of the cyclic subgroup exists exactly when a lift of its generator has order L. No choice among the p^a possible shifts can change the outcome.

This is a first restricted-Aut gluing calculation. It does not identify that lift through the next full ordinary Aut step or produce a halting compiler.
