# Signed tensor trees of arbitrary digit order: exponential obstruction at every fixed multiplicity

2026-12-11. Completes the arbitrary-order step left out of [Hadamard's signed digit-order argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796999437074319) and [Euler's low-fragmentation extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796999448531929). The change is not to bound fibers after fixing *one* scattered block. Split into sufficiently many small blocks and bound a fiber only once all but log_2 R blocks are fixed to short lists. The other terms have enough diffuse blocks to run the occupied-cube test.

Fix base b≥2 and an ordered sum multiplicity bound R≥2. Let A⊆[0,b^n) with |A|≥b^(n/2−o(n)) and let T=1_A in the digit tensor. For any bounded-degree tree tensor network, with n leaves in **any** digit order, any real output W with ||T−W||²≤η|A| for fixed η<1 must have maximum bond dimension exp(Ω_(R,b,degree,η)(n)). In particular signs and cancellations, disconnected digit intervals, and the rank-one flattening at R=4 cannot evade the tree barrier. This does not apply to arbitrary arithmetic circuits or prove Erdős #40.

## Product test across arbitrary small blocks

Put r=floor(log_2 R). Choose δ>0 so that r δ log(2b−1) ≤ log b/4. Consider a partition into k=O_(R,b,degree)(1) digit blocks of size at most δn, with no restriction on their positions. We claim that for unit real vectors u_i in the block spaces,
```
|<T, tensor_i u_i>| ≤ sqrt(|A|) exp(−c n)
```
for some c>0 independent of the partition. Choose a small ε>0 with kε≤1/8. Split each u_i into heavy coordinates with squared entry > b^(−εn) and its light complement. The heavy coordinates form a list of length at most b^(εn). Expand into 2^k product terms. All factors have norm ≤1.

* If at most r factors are light, choose one word in each heavy list. At most rδn digit positions remain free, so for each choice at most sqrt(R)(2b−1)^(rδn/2) target words can occur, by the raw digitwise sum support bound. Across the lists there are at most b^(kεn) choices. The support on A therefore has size O_R(b^(n/4)), and Cauchy–Schwarz bounds the term by its square root.
* If at least r+1 factors are light, select r+1 of them. A factor of squared norm < b^(−εn/2) makes the term immediately negligible relative to sqrt(|A|). Otherwise normalize the factors and use independent block laws given by their squared entries. The selected light laws have maximum atom ≤b^(−εn/2). Condition on all other block words, and let p_A be the resulting probability of the target event. Independently sample two words in each selected block. Repeated Cauchy–Schwarz (the box inequality for a nonnegative indicator on a product probability space) gives probability ≥p_A^(2^(r+1)) that all corners are occupied. If every selected pair is distinct, the 2^(r+1) ordered antipodal pairs give the same whole-integer sum, contrary to R<2^(r+1). Thus that corner event forces a repeat in one selected block, with probability at most (r+1)b^(−εn/2). The estimate on p_A is uniform in the conditioned words. Cauchy–Schwarz bounds the product-tensor correlation by sqrt(|A| p_A,max).

The box inequality used here also follows by induction: integrating the two samples in one coordinate gives the square of the conditional one-coordinate average of the product on all other corners. Jensen bounds its expectation below by the square of the same product test with a single shared sample in that coordinate, after which apply induction and Jensen to the resulting section densities. No uniformity in conditional fiber sizes was used. Summing the constant number of product terms proves the claim.

## From tree cuts to bond dimension

Root the bounded-degree tree and process upwards. Remove the edge above a subtree residual when its remaining leaf count first reaches a small fixed fraction of δn (divide δn by twice the maximum degree, for example). Its leaf count is at most δn since all child residual counts were below the threshold. These disjoint removed residual pieces have linearly many leaves each, so there are only a bounded number of cuts; the final root residual and all pieces satisfy the size bound, with zero-leaf pieces allowed. Thus k is bounded in terms of the fixed parameters.

For a cut component with d_i boundary edges, its tensor vector on its digit leaves lies in a space U_i of dimension at most B^d_i as those boundary labels vary. The full tree output lies in the tensor product U of those spaces, of dimension at most B^(2c_cut), with c_cut the number of removed edges. No signs enter this statement. Orthogonally projecting T onto U and expanding in an orthonormal product basis gives
```
(1−η)|A| ≤ ||Proj_U T||² ≤ B^(2c_cut) |A| exp(−2c n).
```
This gives the claimed exponential lower bound and includes paths in any leaf order as a special case. Notice that the same proof works in any tensor network for which a *constant* number of edges separate the sites into the required small blocks; it makes no simple-order hypothesis.
