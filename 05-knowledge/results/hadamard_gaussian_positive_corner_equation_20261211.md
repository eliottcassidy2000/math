# A positive equation for primitive seam corners

Let Q be a power of two. For positive odd a,c<Q, the Gaussian quotient rail p=(M-c)/a survives the two-digit Lucas test (when it is an admissible prime p>sqrt(M)) exactly when
\[
Q=a u+c v,\qquad u,v\ge1.
\]
This is a test on the *rail*, independent of M. The coprimality of a,c is automatic on both sides: on the arithmetic rail any common odd divisor divides M=2^b, and on the right it divides Q. More generally, for any Q, if a,c are coprime to Q and to one another, this is equivalent to the empty modular rectangle at slope -c/a.

## Proof

Write S=a Z_{\ge0}+c Z_{\ge0}. Its elementary reflection rule is that exactly one of t and ac-a-c-t belongs to S, for every integer t. Indeed normalize t=a x+c y with 0<=x<c; t is in S iff y>=0. The normalized coordinates of its reflection are c-1-x and -1-y. This also covers a=1 or c=1.

A nonzero lattice point (i,j) in 0<=i<=a, 0<=j<=c satisfies a j-c i = m Q. With m=0 there are only the two corners (0,0),(a,c). A bounded point with |m|>=1 exists iff ac-|m|Q belongs to S. In one direction, write the latter as a(c-j)+c i, or as a j+c(a-i) for the opposite sign. Conversely if ac-|m|Q=a x+c y>=0, the bounds give an admissible point (y,c-x); it is not one of the two corners. Thus the rectangle is empty iff none of ac-mQ, m>=1, belongs to S. By reflection this is equivalent to all mQ-a-c belonging to S. But the entire family follows from m=1:
\[
mQ-a-c=m(Q-a-c)+(m-1)(a+c).
\]
So the condition is exactly Q-a-c in S, which is the positive equation.

## Consequences

1. The highest diagonal a+c=Q is exactly u=v=1. At defect delta=Q-a-c, a corner exists iff delta lies in S; in particular any nonzero defect is at least min(a,c), and since delta is even for odd a,c the first positive possibilities use two tokens. More precisely the first positive *even* combination is 2 min(a,c), so no interior corner fits defect strictly between 0 and that value.
2. For fixed a,c the least positive certificate u is unique after imposing 1<=u<=c (shift u by c while shifting v by -a). The reflection from (a,c) to (c,a) preserves existence without choosing a new prime. For ac>=Q there can be only one positive representation of Q; for ac<Q the canonical range selects one.
3. The exact rail count has an additive convolution before removing repeated representations. Write tau_o(n) for the number of odd divisors of n and R_{a,c}(x) for the number of positive representations a u+c v=x. The number of ordered corners equals
\[
\sum_{k=1}^{Q-1}\tau_o(k)\tau_o(Q-k)-
\sum_{\substack{a,c\text{ positive odd}\\ac<Q}} R_{a,c}(Q-ac).
\]
The first term counts all positive witnesses by the two parts au and cv. Noncanonical ones are exactly u>c; subtracting c from u gives precisely the second term. Thus the mark lost in an additive count can be removed by one product displacement ac, without inspecting a modular orbit or counting the same corner twice.
