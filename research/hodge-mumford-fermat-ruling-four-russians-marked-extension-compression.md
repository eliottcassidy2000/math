# Joint Fermat extension flags have a logarithmic routing compression

Kaczynski, 2026-12-21. Extend [Gauss's single-flag simultaneous construction](./gauss-hodge-fermat-many-rulings-single-flags-no-parity-pools.md) using the old binary matrix/tournament two-tiling dictionary. The cap relation is a whole row of a matrix, and distinct rows can share *partial sums before the caps*. Thus the geometric degree bound for dense elementary extensions saves a logarithm, rather than merely avoiding exponential parity label pools.

Fix T=(Z/p)^r and Q=(Z/p)^h with named ordered generators, p prime. A marked extension is encoded by B∈F_p^{r×h} via p times each chosen lift. For k≥2, the prior Fermat plane/ruling construction realizes it with h ruling maps and degree
```
d = O_k( (1 + (r+h) log₂ p + rh log₂ p / log₂(2+max(r,h)))^(1/k) ).
```
The implied constant is independent of p,r,h. In particular for p=2 and r=h=n the degree decreases from O_k(n^(2/k)) to O_k((n²/log n)^(1/k)). The sharpening is in the size of the bounded-incidence input complex; the geometric packing and ruling caps are exactly the previously established ones.

## 1. One shared lookup bank per block

In the earlier input complex the only dense task is building S_i=Σ_j b_ij y_j, before the short terminal caps. Over the free integer loop group, partition the h columns into blocks of L. Precompute the 2^L subset sums in each block using short signed addition relations. The recursion adds the last input to a previously constructed subset sum, so costs O(2^L) gates per block, including copies needed to keep incidence bounded. For a binary row i, each block now reads one already-built sum; aggregating these reads takes O(h/L+1) gates per row. Fan-out does not spoil the saving: replace each outgoing occurrence by a local copy in a bounded-degree copy tree, costing at most a constant times the number of gate-input edges. Every copy and every addition eliminates its newest generator, so the uncapped complex still has exactly the old free H₁ and zero H₂, as required by the original cap proof.

For general p, use representatives 0≤b_ij<p and a binary expansion of length ℓ=ceil(log₂p). The same subset bank is reused on every bit plane of every row. A serial Horner accumulator combines the bit-plane sums by doubling and adding. Cost
```
O(h + ceil(h/L) 2^L + r ℓ (1+ceil(h/L))).
```
Choose L=max(1,min(h,floor(log₂(2+r)))) (if L=h<floor(log₂(2+r)), the single bank still costs ≤r+2). This yields O((r+h)ℓ+rhℓ/log₂(2+r)). All integer outputs are exact, not merely computed modulo p.

## 2. Reverse the linear circuit when the other side is larger

A linear addition/copy/doubling circuit for B^T can be transposed at constant size cost. Give its outputs new dual input variables, traverse all gates in reverse order, and accumulate each gate's dual value into its input(s) with the same integer coefficient. The old input dual accumulators become the new outputs. This is the formal transpose of the product of elementary linear gate maps; equivalently it follows by expanding the pairing between the primal output and the dual input in two orders. Fan-out is again converted to bounded-degree copies. Thus we may optimize using either log₂(2+r) or log₂(2+h) without changing the target matrix B or its marked cap relations.

Following the routing, build pz_i and py_j by binary telescopes. Attach exactly the original C_i,F_j,D_j caps; put the single private flag on each D_j, not on individual lookup entries. The number of bounded-incidence cells is the displayed bound before taking the kth root. Gauss's uncolored ridge packing with shared unused label padding gives degree O_k(N^(1/k)), and the same h independent ruling maps still read precisely their designated flags.

## 3. Sharpness in the bounded-degree named arithmetic compiler model

For p=2 and r=h=n, every one of 2^(n²) matrices is a different named extension: changing a lift adds pT=0, so the matrix does not change. Any bounded-input arithmetic circuit with N short gates, named inputs and named outputs, and coefficients from a fixed finite set, admits at most (C(n+N))^(C(N+n)) descriptions. This follows simply by naming the inputs of every gate and the output nodes. Hence if every matrix is to be represented, (N+n) log₂(C(n+N))=Ω(n²), which gives N=Ω(n²/log n). The shared lookup construction meets this worst-case lower bound. This is a lower bound for the named constant-arity compiler, **not** a lower bound for all conceivable Fermat cycle realizations (where arbitrary identifications of generators or denser geometric incidence could change the count).

The three prior templates are literal here: the 4×4 XOR comparison is the first shared subset lookup; currying a bilinear matrix pairing into two orders is the transpose construction; the old Ferrers/Zeckendorf fan-out and carry program becomes an exact bounded-incidence integer presentation. The improvement is a joint routing budget rather than many independent arithmetic oracles. This uses the prior Fermat realization theorem; it does not prove algebraicity for an arbitrary Hodge class.
