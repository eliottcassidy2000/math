# Exact XOR budget for any rank-r projection of a finite-field product

**PROVED**, for symbolic comparison inputs. Extend [Gauss's mixed wall transport for multilinear tensors](https://github.com/eliottcassidy2000/math/blob/14c79509b818ca4c135bc673eb4885ac491580c6/research/gilbreath_mod16_joint_bilinear_transport_20261214.md), where the complete k-fold field product needs kd XOR reads and a scalar projection has an upper bound.

Let k,d≥1, fix a binary basis of F_(2^d), and take independent inputs x_1,…,x_k in that field. For any surjective binary linear L:F_(2^d)→F_2^r with 1≤r≤d, the exact worst-case adaptive parity-query depth for L(x_1…x_k) is **(k−1)d+r**. It is zero for the zero projection. Arbitrary linear queries can mix all input blocks; the lower bound still holds.

Upper bound: read the first k−1 field elements. Multiplication by their known product is linear in x_k. Ask for its r projected linear forms, or stop if the known multiplier is zero.

Lower bound: choose any nonzero target z in F_2^r. Its preimage in the product field has 2^(d−r) elements, all nonzero. Each nonzero field element has exactly (2^d−1)^(k−1) factorizations into the k entries. Hence the total fiber has exact 2-adic valuation d−r. A parity decision tree with worst-case depth <(k−1)d+r partitions the original kd-dimensional domain into affine leaves all of size divisible by 2^(d−r+1). A nonzero target fiber cannot be a union of such leaves. This in fact forces some input in every nonzero projected fiber to attain the sharp budget.

**Multiplication-table control.** Replace the field by the coordinatewise binary algebra F_2^d, and observe r named coordinate products instead. Now the optimal cost is exactly kr: only the kr corresponding bits matter; the preimage of the observed all-one word is an affine fiber of size 2^(k(d−r)), proving the matching lower bound. The product tables occupy the same binary input format and both are multilinear; the product in the field mixes every named projection, while the coordinatewise table does not. For example, for k=3,d=4,r=2 the budgets are 10 versus 6. Gauss's transport realizes both symbolic tensors by changing the wiring and output source masks, so matching the number of gates or observed coordinates does not fix the probe budget.

The field table statement is invariant under binary basis changes. It requires no arithmetic input about local Frobenius on actual prime data and does not identify a global absolute shtuka or bound the Gilbreath wall.
