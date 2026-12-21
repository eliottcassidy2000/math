# Finitary-invisible normalizer membership jumps at ω

The [uncolored full-product normalizer clock](./littlewood-recaman-relative-normalizer-halting-uncolored-tournament.md) has a proper self-normalizing union H_ω on the nonhalting branch. [Euclid's finite-tuple test](https://github.com/eliottcassidy2000/math/blob/9573d1d7b376ff9ea852573625cd60871e50fe29/research/euclid-normalizer-omega-finite-tuple-invisibility.md) shows that every finite vertex probe misses the distinction from the full product. For uniformly computable coordinate lists, there is also an exact *effective* separation: membership at a fixed finite rung is Π⁰₁-complete, and membership in the ω union is Σ⁰₂-complete. This concerns the infinite-product representation, not finite seed automorphism towers.

For a tuple g=(a_j,b_j^m_j), put d_j=j−v₃(a_j) in {0,…,j}, using d_j=0 for a_j=0. In the all-active clock,
```
g ∈ H_n iff ∀j (d_j ≤ n);
g ∈ H_ω iff ∃n ∀j (d_j ≤ n).
```
For the stated upper bounds the input is a uniformly computable coordinate family, or an index promised to return a legitimate coordinate at every j. The problem of recognizing whether an arbitrary program is total is not included. The lower bound reductions below output coordinate programs that are total with a simple bounded running rule at each j.

## A fixed finite rung detects nonhalting for a coordinate program

Given M, take d_j=0 until M has been seen to halt within j simulated steps, and d_j=min(j,n+1) thereafter. Encode d_j by a_j=3^(j−d_j) when positive and by 0 when zero, with the b component identity. This is a total coordinate algorithm. Membership in H_n holds exactly if M never halts. Notice that the **ambient clock is fixed** throughout the reduction; only the represented element changes.

## At ω the problem is bounding an entire computable register

Given any computable predicate R(e,u,v), at stage j let u_j be the least u≤j passing the first j tests R(e,u,v); if none pass set u_j=j+1. Put d_j=min(j,u_j) and encode the same way. If some u satisfies every test, u_j and hence d_j are bounded (once j≥u, the least candidate is at most u). If not, each fixed finite set of candidate u values eventually fails forever, so d_j tends to infinity. Consequently membership in H_ω is equivalent to ∃u∀v R(e,u,v). This proves the general Σ⁰₂ lower bound directly.

For comparison, replace the product by the finite-support subgroup and **give the support list explicitly**. Membership in H_n then needs just the finitely listed depths, and H_ω is the entire restricted sum. Nonetheless both versions give all the same finite vertex orbit tests at the limit. The effective presentation, not the finite tournament observations, is what changed. This is why a coordinate-program construction with a halting or finiteness readout cannot be substituted for a finite multiplication table issued at time zero.
