# A local transport deficit survives splitting the reserve

For the [Rule 126 endpoint component bounds](https://github.com/eliottcassidy2000/math/blob/69c958157d9588d0e01fe2977d3d88466acb689e/research/rule126-first-cap-left-right-stationary-certified-shares.md), the tight forbidden interval is not the whole lost stationary capacity. The following continuum cut certificate gives a way to locate this extra loss without re-solving both discrete graphs.

For any allowed reserve region $E$ (e.g. the left side), put $\nu_E=\nu|_E$. At cap $b$ define for a shifted prefix window $I_x=(x,\min(x+b,1)]$
$$
w(x)=\big[\nu_E(I_x)-B(\min(x+b,1))+A(x)\big]_+ .
$$
If $\sigma\le\nu_E$ is a feasible reserve, its lost measure $\tau=\nu_E-\sigma$ satisfies $\tau(I_x)\ge w(x)$. In particular **any disjoint family of windows** gives the lower bound $\sum w(x)$ on lost stationary mass in $E$. A stronger certificate allows overlap: for any nonnegative integer multiplicities $k_x$ on finitely many marked windows,
$$
\tau(E)\ge
\sum_x k_x w(x)-\int_E\left(\sum_x k_x\mathbf 1_{I_x}-1\right)_+\,d\nu_E.
$$
Indeed $\sum k_x\tau(I_x)$ charges each lost point by its coverage multiplicity. The first unit of coverage costs at most the total lost mass, and every additional charged unit is bounded by its available common mass. Subtract the latter. This is the continuum counterpart of [backward-capacity charges in the interval chain](https://github.com/eliottcassidy2000/math/blob/f8d87e07403121fdaea6ae38aa894f25452589a9/research/euler-rule126-stationary-budget-interval-chain-dual.md), formulated directly on a finite set of named windows.

There is a converse at the level of **supremum over finite certificates**, with no equality assumption on any particular chosen family. For finitely many windows, partition $[0,1]$ by their endpoints and optimize the lost mass per cell with box capacities. Linear-program duality gives the same inequality with nonnegative real weights instead of integers: eliminate the capacity dual variables to obtain the positive-part integral. Feasibility and optimality extend from the finite restrictions by compactness of measures dominated by the nonatomic $\nu_E$. If a proposed loss bound fails globally, the corresponding weakly closed window constraints together with the loss bound have empty intersection, and some finite subset already fails. Thus real-weight finite certificates recover the exact optimum. The finite interval incidence matrix has consecutive ones in each window row, and with the capacity inequalities it is totally unimodular. Since the dual right-hand side is the all-one objective vector, one can choose an integral optimal dual solution even for real window masses. In particular integer window multiplicities suffice in the displayed supremum.

This is a local transport identity for the public Rule 126 comparison and other nonatomic ordered loads. It does not numerically identify the smallest witness family for either component.
