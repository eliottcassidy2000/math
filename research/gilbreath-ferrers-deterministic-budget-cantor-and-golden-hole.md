# Deterministic Ferrers queries have Cantor budget sets and one golden plateau

[Euler's randomized frontier](https://github.com/eliottcassidy2000/math/blob/fb4ce64d04d135d6468b94767d316eb4ee566601/research/euler-ferrers-selective-seam-bit-tradeoff.md) permits a fractional purchase on the boundary separation class. Here a policy sees just the exact gap value, has no independent randomness or other side information, and either buys the orientation bit on that value or does not. The model is the limiting synthetic binary schedule law, not a prime model.

Write rho for high density, q=1-rho, x=max(rho,q^2), z=min(rho,q^2), r=rho q^2. Gap atom (i,d), i>=0,d>=1, has cost
```
w_(i,d) = rho q r^i (x^d+z^d)
```
and benefit p_d w_(i,d), where p_d=z^d/(x^d+z^d). A query budget is an upper bound on total expected paid reads.

**Away from the golden density.** On the randomized segment for separation d, let L_d be the total weight of smaller separations, and W_d=rho q (x^d+z^d)/(1-r). The deterministic optimum equals the randomized optimum at exactly
```
L_d + W_d * {(1-r) sum_(i>=0) e_i r^i : e_i in {0,1}}.
```
This is a translated Cantor set of dimension log(2)/log(1/r), because r<=4/27<1/2. In particular almost every interior budget on every randomized segment has strictly larger deterministic error.

Proof: p_d strictly decreases. Equality forces exhaustive purchase at all smaller separations, no purchase at larger separations, and total spend equal to the budget. This follows by subtracting the alleged policy's benefit from the optimal randomized line with slope p_d. Within class d, deterministic spending is precisely the indicated geometric subset sum. The binary choices in its construction contract by r and their two images are disjoint; after k choices there are 2^k pieces of length r^k separated on that scale, giving the stated dimension. Compactness of the product of choices and uniform convergence of the sums (by total mass at most one) ensures the constrained optimum is attained.

Quantitatively, if the target residual spend on class d is s, let C_d be its compact subset-sum range, p=p_d, and gamma=min(p,p_d-p_(d+1),p_(d-1)-p_d), omitting the last term for d=1. The deterministic excess error lies between gamma dist(s,C_d) and p(s-max(C_d intersect [0,s])). In fact if a is omitted spend from smaller d, b is added spend from larger d, c is chosen spend at d and t is unused budget, then c-s=a-b-t. The loss against the randomized line is at least gamma(a+b+t); buying the largest feasible boundary subset after all smaller d gives the upper bound.

**At the golden density.** Put x=z=rho=(3-sqrt(5))/2. Now r=x^2 and all benefits are half the costs. Let w=2 rho q x, the weight of the unique atom (0,1), and W=sum_(i,d)w_(i,d)=w/[(1-x)(1-x^2)]. Exactly the following budgets can be spent:
```
[0,W-w] union [w,W].
```
Thus the best deterministic error is (W-Q)/2 at budget Q in those intervals and is the constant w/2 for W-w<Q<w (and zero beyond W). In particular there is just one forbidden open interval; at its right endpoint the optimum jumps down.

For the proof, the atom values are 2 rho q x^e for e>=1, with multiplicity floor((e-1)/2)+1 from e=2i+d. Every atom from e>=2 is smaller than the total of later atoms: even restricting to e+1 and e+2 yields at least 2x+2x^2=8x-2=10-4sqrt(5)>1. For a positive summable sequence in decreasing order with each term no larger than its remaining tail, every spend up to the sum is possible: if the current residual fits in the remaining tail, skip the term, otherwise take it; the residual always stays between zero and the remaining tail and tends to zero. Therefore the e>=2 atoms spend an entire interval. The e=1 atom exceeds their total, since (1-x)(1-x^2)=5-2sqrt(5)>1/2. Adding or omitting it produces the two intervals. 
