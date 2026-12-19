# One missing fold address: exact capacity defect and sharp span

[Hadamard's saturation theorem](https://github.com/eliottcassidy2000/math/blob/a0b0c6db968a57b24de9f753bf3cf7372128905a/research/hadamard-gilbreath-fold-saturation-signed-exponent-box.md) gives the signed box at full capacity. The near-capacity case has an exact defect expansion. In particular **one missing input** has only two mechanisms and its optimal span can be computed explicitly.

Let S be the prescribed nonempty set of nonnegative integer final heights, W=max S, and let F be k≥2 successive integer absolute folds with nonnegative centers c_1,…,c_k on nonnegative inputs. Set A_(k+1)=S and let A_i be the nonnegative integer preimage of A_(i+1) under fold i. In the fully saturated case |A_1|=2^(k−1)|S∪(−S)|.

## Defect digits

Write ℓ_k=#{s∈S:s>c_k}. For i<k put

    ℓ_i = #{y∈A_(i+1): y>c_i} + 1[0∈A_(i+1)].

The preimage of a positive y is the distinct pair c_i±y, with the minus branch removed when y>c_i. The preimage of zero is only c_i. Fibers of different targets do not collide. Expanding the resulting cardinality recurrence gives the **exact** final deficit

    2^(k−1)|S∪(−S)| − |A_1| = Σ_(i=1)^k 2^(i−1)ℓ_i.

Consequently deficit smaller than 2^m guarantees that all inverse stages i≥m+1 are individually full. This is a weighted integer statement, not parity: a missing address near the target erases all its downstream sign descendants. In particular a deficit of one occurs iff the entire suffix of k−1 folds is saturated and ℓ_1=1. If M and M_2 are the largest and second-largest points of A_2, there are precisely two possibilities:

- A_2 contains zero and c_1≥M (the zero branch does not double);
- A_2 is strictly positive and c_1<M, but all other points of A_2 are ≤c_1 (exactly the negative reflection of M is cut off).

The second clause also covers a singleton A_2, without reference to M_2.

## Sharp span when exactly one input is missing

If W>0 let g be the difference between the largest two elements of S∪(−S). If W=0 set g=2. Then the minimum span max A_1−min A_1, among schedules with deficit one, is

    2^k(W+1)−2−max(2,g).

Take the suffix at its minimal full-width parameters. In the first case above, the minimal maximum of A_2 is M=2^(k−1)(W+1)−2, and is achieved by having entrance center c_2 equal to the remaining radius. The other suffix centers satisfy the strict doubling inequalities. At the first fold c_1≥M, and both extreme preimages c_1±M are present, so the optimal span in this case is 2^k(W+1)−4.

In the second case, the strict positivity of A_2 instead requires c_2 to exceed the remaining radius by at least one. Thus M≥2^(k−1)(W+1)−1. When W>0, the largest two points of the signed suffix box differ by g: changing a suffix sign subtracts 2c_i>2W≥g, whereas changing just the terminal signed height subtracts g. The extremes of A_1 are c_1+M and c_1−M_2, hence the span is M+M_2=2M−g. It is minimized at the minimum strictly positive suffix and realized with c_1=M_2. When W=0 and k≥3, the two largest points differ by 2 min_(i≥3)c_i. Put a=c_k; strictness implies c_k is the smallest of these centers and a≥1. The doubling inequalities give M≥2^(k−2)(a+1)−1, so 2M−2a is minimized at a=1 (also a tie for k=3). This gives the same formula with g=2. When W=0 and k=2 the one-short packet is a singleton, so span zero agrees with the formula.

For S={0,d} with d odd, g=d. Thus most of the full packet can survive with a span saving of d when d≥3, even though accepting all inputs requires the full Ferrers sign box. The weighted defect stages and the [near-halving marked-origin defects](./gilbreath-near-halving-crease-defect-and-marked-origin.md) use the same powers of two in different directions: one counts inverse branch descendants; the other measures geometric width uncertainty. Their identities do not supply the crease schedule of the actual prime triangle.
