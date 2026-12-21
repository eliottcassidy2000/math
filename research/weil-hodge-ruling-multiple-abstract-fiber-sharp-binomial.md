# A multiple can hide a sharp binomial number of ruling Smith types

Fix the old finite torsion group T and the free ruling divisibility g. Write E_r(t)=(Z⊕T)/<(p^r g,p^r t)> for one fixed prime p, with E_0 denoting the single-ruling quotient. Invert the [all-multiple Smith law](https://github.com/eliottcassidy2000/math/blob/16a8b56e01ad0e8695437dbd777443c343a94f87/research/shannon-hodge-fermat-ruling-all-multiple-smith-and-marked-loss.md): how many different **abstract** single-ruling groups can one fixed multiple-ruling group hide?

With s=v_p(g), the answer is **at most binom(s+r,r)**, and the bound is attained by an explicit fixed old T for every s,r. In particular the ruling difference can merge exactly s+1 different abstract single-ruling groups in one fiber at p=2. This is a different count from the [kernel on marked extension classes](https://github.com/eliottcassidy2000/math/blob/0c11455d46a7ebbaa1bf973d0749b4625fb7e411/research/weil-hodge-fermat-any-ruling-extension-optimal-degree.md), which can have many more elements.

## First-hit reconstruction

Write T_p=⊕_i Z/p^(a_i), with coordinate valuations w_i=v_p(t_i) and w_i=∞ for zero. In the quotient of Z_(p)⊕T_p modulo p^k, the order of the relation (g,t) is p^D(k), where
```
D(k)=max(0,k−s, max_i(min(a_i,k)−w_i)).
log_p |E_0,p / p^k E_0,p| = k + Σ_i min(a_i,k) − D(k).
```
Thus E_0 and D determine each other with T and g fixed. Multiplying the relation by p^r changes D(k) to max(0,D(k)−r). For l≥1 define k_l as the first k with D(k)≥l. Then
```
k_l=l+v_l,      v_l=min(s, min{w_i : a_i−w_i ≥ l}).
```
The sequence v_l is nondecreasing, takes integer values in [0,s], and is eventually s. The multiple-ruling group retains exactly the first-hit times k_(r+1), k_(r+2), …, reindexed as the first hits of the clipped profile. Equivalently it knows the tail v_(r+1),v_(r+2),… . With a fixed visible tail beginning at u, the r hidden entries form a nondecreasing word over 0,…,u. There are at most binom(u+r,r) choices, and hence at most binom(s+r,r) in general. These words distinguish possible E_0 by the quotient-size formula. At primes other than p multiplication by p^r is a unit, so the original primary types there are already visible.

## A family that attains the bound with one fixed T

For positive s,r fix
```
g=p^s,      T=⊕_(a=1)^(s+r−1) Z/p^a.
```
Given any nondecreasing length-r word in [0,s], take every constant run with value w<s and last index l (one-based). In the summand with exponent a=w+l put the torsion coordinate p^w; put zero in every unused summand. The exponents w+l are strictly increasing across runs, and in range. This coordinate has valuation w and survives as a candidate in the first-hit minimum exactly for indices 1,…,l. Thus the successive runs realize exactly the chosen word, and all later v_l equal s. Every chosen t has order dividing p^r, so all the multiple groups are literally the split group Z/p^(s+r)⊕T. The original Smith types are all distinct. With s=0 or r=0 the bound is trivially one and is attained by t=0.

For the ruling difference r=1 this gives s+1 distinct original types using old torsion ⊕_(a=1)^s Z/2^a, all with the same doubled type. For example with g=4 and T=C₂⊕C₄ the three original types are C₂⊕C₄⊕C₄, C₄⊕C₈, and C₂⊕C₂⊕C₈. Their common doubled group is C₂⊕C₄⊕C₈. In general the constructions are realized on complex Fermat models by the [binary marked ruling packing](https://github.com/eliottcassidy2000/math/blob/0c11455d46a7ebbaa1bf973d0749b4625fb7e411/research/weil-hodge-fermat-any-ruling-extension-optimal-degree.md). This theorem is about abstract group recovery with fixed old data, not the pinned residue or full Hodge lattice.
