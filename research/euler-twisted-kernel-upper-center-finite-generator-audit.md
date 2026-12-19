# Finite marked tests for the upper center of a noncommuting shear module

The [noncommuting central-series formula](https://github.com/eliottcassidy2000/math/blob/1121ebee351a50a4db09cf9ff02383faafbf9e8f/research/automorphism-loop-nonscalar-shear-central-series.md) writes (Z_j(H\rtimes A)=H_j\rtimes C_j) with (H_j=\operatorname{Ann}_H(I^j)). Its iterated commutator test appears to branch over all of A at every level. Two reductions give a finite audit on named generators, which sharpens the distinction between a genuine noncommuting obstruction and redundant words.

Choose a generating list S of A and an additive generating list E of H. Then
```
H_j = { h : (ρ(s_j)-1)…(ρ(s_1)-1)h=0 for every (s_1,…,s_j) in S^j },
C_j = { a : [a,s]∈C_(j−1) for all s∈S,
              (ρ(a)-1)e∈H_(j−1) for all e∈E }.
```
For H the first condition can instead be iterated as (h\in H_j\) iff ((ρ(s)-1)h\in H_{j-1}\) for each s; there is no need to materialize all words in (S^j). For the C test the ambient list S may also be reduced at each level to a generating list of (A/C_{j-1}).

**Proof.** The (H_i) are A-invariant, either by their definition as annihilators of a two-sided ideal or by their upper-center interpretation. Modulo H_(j−1), being fixed by every generator is equivalent to being fixed by the entire group (inverses fix the same elements). Induction gives both the one-step and product conditions. Similarly C_(j−1) is normal in A because it is (A\cap Z_{j-1}(H\rtimes A)). An element is central in (A/C_{j-1}) iff it commutes with generators there. The module condition is linear in e, and testing an additive generating set is equivalent to testing all of H. This proves the reductions without treating the noncommuting differences as commuting polynomials.

For example if A has d generators and H is elementary abelian of dimension m, the H part can be computed by successive simultaneous inverse images of subspaces under d fixed m×m matrices over F_p. Its dimensions strictly increase until saturation: if H_j=H_(j+1), the same inverse-image equation forces every later equality. Thus at most m strict advances are possible. These are upper-center audits, not an identification with the actual canonical tower kernel or a loop construction.
