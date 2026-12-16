# One shared conductor digit repairs the Neményi–Mac Lane boundary read

This continues the [single-stress two-track construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) and its [golden return](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_quintic_ramified_transport_20261209/README.md). In that construction the same fixed Neményi net and Airy field give A(2) along the pressure line and A(2 cos(2π/5)) for the angular deviator. The four transfers of lengths (1,1,1,2) have a literal Mac Lane pentagon on named sample records. The new question is inverse: after keeping both normalized sample tracks and the full Dirichlet endpoints, what still cannot be reconstructed?

Classical inputs: [Neményi's 1933 paper](https://doi.org/10.1002/zamm.19330130506), [Sáenz's five-constant theorem](https://link.springer.com/article/10.1007/s00707-008-0118-3), [Mac Lane's 1963 coherence paper, §3](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf#page=6). The inverse result below is algebra over the glued sampling model, not a statement about arbitrary elastic bodies.

## Exact residual fiber

Use an odd prime l (l=5 in the stress pentagon), f the real cyclotomic polynomial for 2 cos(2π/l), and B=Z[X]/((X−2)f). Equivalently B=Z ×_(F_l) O, where O=Z[2 cos(2π/l)] and the common quotient on O is O/(π)=F_l for π=2 cos(2π/l)−2. Put R=B/l^k B, k≥1. First record a=u_0 in R and let b=u_1. The recurrence is u_(j+1)=X u_j−u_(j−1). The known return A(X)^l=I+fJ gives u_l=a+f(b−a). Multiplication by f depends on b only via b evaluated at X=2 mod l^k: f g=g(2)f, and f is primitive in B. Thus the raw endpoints locate one entire normalized coordinate of b but do not determine b.

Now also record b in both normalized branches, Z/l^k and O/l^k O. Its remaining ambiguity is exactly
```
T = F_l · l^(k−1) f  ⊂ R.
```
Indeed, a representative of the kernel is a pair (l^k s,l^k t); after dividing both by l^k it belongs to B exactly when the residues of s and t agree. Their difference modulo l therefore identifies the kernel with F_l. The displayed generator has pair (l^k,0). Since f²=lf, fT=0; so the full endpoint u_l in R does not remove *any* of that ambiguity. One l-way mark, and no smaller alphabet, is necessary and sufficient to recover an initial unknown b once a and both normalized branch reads are given.

## Two ways to retain exactly the missing information

1. **Retain one interior sample.** If b changes by t in T and a is unchanged, then u_j changes by C_j(X)t, where the transfer polynomial satisfies C_0=0, C_1=1, C_(j+1)=X C_j−C_(j−1). On T, X acts as 2, so C_j(X)t=j t. Exactly the times j not divisible by l distinguish the l choices. At l=5, *every* proper nonzero interior time works; a lap endpoint never does. Only the coordinate along the residual fiber needs to be retained, not the whole sample.
2. **Retain a difference of two extra branch residues.** Fix representatives b_0 and b_alpha of the two already-read normalized residues. For a lift b=(z,w), also read z mod l^(k+1) and w mod l^k πO. The single difference
```
 (z−b_0)/l^k − (w−b_alpha)/l^k  in F_l
```
is independent of the lift of b modulo l^k B. Changing the chosen coarse representatives just translates this register. It distinguishes all l choices. Neither branch refinement alone, even with arbitrary depth on that one branch, is sufficient: the pairs (0,l^k) and (l^k,0) represent nonzero opposite elements of T, and each is identically zero in one branch, zero at coarse precision in the other, and invisible at the lap endpoint. This sharpness concerns independently read branches, without a supplied rule coupling their lifts.

For a concrete witness at l=5, k=2, compare b and b+5(X²+X−1). The difference of the normalized tracks is (25,0), so both depth-two tracks see zero. The full lap endpoint also sees zero, but the second interior reading changes by 10(X²+X−1), nonzero modulo 25. This works at every depth with 5 replaced by 5^(k−1).

## What the two coherence claims now say

The two pentagon paths already agree as maps on the full marked records. On (1,1,1,2) all intermediate block eliminations are regular at the conductor; if a procedure *then deletes all interior names* and keeps just the endpoints and the two coarse normalized tracks, the common output nevertheless has the exact l-fold fiber above. Retaining one interior seam, such as j=2, repairs it without changing the associators. This makes precise the difference between changing parentheses coherently and preserving enough data to reconstruct the object. The F_l fiber is not another associativity obstruction, nor an extra dimension of Neményi's physical five-parameter family.
