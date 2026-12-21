# Shared subset routing for many marked Fermat rulings

[Gauss's simultaneous one-flag construction](https://github.com/eliottcassidy2000/math/blob/ce4ac1f3d3fe69538cf14c4ffe4a72c3978753d5/research/gauss-hodge-fermat-many-rulings-single-flags-no-parity-pools.md) routes the whole extension column to one cap and removes the exponential parity pools. A different redundancy remains in the **routing**: many rows use the same partial sum of the input loops. Sharing those partial sums improves the growing-rank degree bound, including for fully marked extensions.

Let \(T=\bigoplus_{i=1}^r C_{m_i}\) and \(Q=\bigoplus_{j=1}^h C_{g_j}\), with the named extension entries \(b_{ij}\) chosen in \(0\le b_{ij}<\gcd(m_i,g_j)\). Let \(L\) be a positive upper bound for their binary word lengths. In Gauss's construction the quantity used for routing can be replaced by
\[
 O\!\left(\min\!\left\{\sum_{i,j}\log_2\gcd(m_i,g_j),\
 (r+h)L+\frac{rhL}{\log_2(2+\max(r,h))}
 \right\}\right),
\]
with the ordinary \(1+\log |T|+\log |Q|\) cap budget retained. In particular for two elementary binary groups the even degree is
\[
 O_k\!\left(\left(1+r+h+\frac{rh}{\log_2(2+\max(r,h))}\right)^{1/k}\right)
\]
using the same \(h\) ruling maps and the same single named flag per whole relation. This is a degree **upper** bound, not a growing-rank geometric optimality claim.

## Exact integer routing

To route the row sums \(S_i=\sum_j b_{ij}y_j\), partition the \(h\) input loops into blocks of length at most
\(t=\min\{h,\max(1,\lfloor\log_2(2+r)\rfloor)\}\). For each block tabulate every subset sum once. One can order the subsets by inclusion size and build each nonempty value using its least indexed member plus the already tabulated sum of the rest. Across blocks the dictionary uses \(O(\lceil h/t\rceil 2^t)\) additions. Each row and each bit plane of \(b_{ij}\) then takes one selected dictionary entry per block and a serial sum. A Horner chain combines the bit-plane sums by doubling and addition. The total number of additions, uses, and output links is \(O((r+h)L+rhL/\log_2(2+r))\): when \(t=h\) there is one block and its dictionary costs \(O(r+h)\); otherwise \(2^t=O(r)\). All the values are **integers**; the binary labels choose subsets, but no addition is taken modulo two.

There is a symmetric bound with the denominator \(\log_2(2+h)\). Build the circuit for the transpose and reverse the linear graph to route the original matrix. Indeed each edge carries one coefficient and reversing all edges transposes the product of the linear maps; vertices that copied a value now add incoming contributions, and vertices that added now copy. Equivalently use the reversed-path expression for each entry. Each needed fan-in or fan-out tree has size linear in the number of its incident uses, so reversal does not inflate the order of the size bound. Choose the better direction. Empty sums are zero and can be omitted.

Each gate can be implemented as the relation “new loop = old linear combination” with at most two input terms, using a copy chain wherever a loop is used many times. Every such relation eliminates only its new loop. Consequently the uncapped first homology is still free on the old named loops, with no new second homology; the terminal caps and the one full relation flag per column remain exactly those of the original construction. The bounded-incidence subdivision and ridge packing therefore apply with the reduced cell count. This improvement needs no basis change in \(T\) or \(Q\).

## Scope of sharpness

For named binary matrices this logarithm is sharp in the abstract bounded-arity routing model, in the worst case. A size-\(N\) circuit with \(N\) counting the input and output locations, a fixed finite gate alphabet, and \(O(N)\) wires has at most \(2^{O(N\log(N+2))}\) descriptions. There are \(2^{rh}\) different binary tables on the named inputs and outputs, so some require \(N=\Omega(r+h+rh/\log_2(2+r+h))\). This argument does not bound general geometric realizations: their embeddings, markings, and possible unbounded-valence relations are not required to be circuits of this type. The shareable object here is the exact partial loop sum, not the ruling or its prescribed flag.
