# Biased decagon orientations: exact mixing, optimal allocation and capacity cost

Use the [decagon seam-deficit model](decagon_random_seam_deficit_capacity_independence_20261212.md): three nonzero directions in the plane over F2, with orientation reversal toggling the direction of that arm. Allow independent orientation bits with absolute bias b_e in [0,1). Condition on the full vector of edge counts, not on the sum of the counts.

## Exact conditional TV and exponential allocation

Let A,B,C be the absolute values of the three nonconstant Fourier coefficients. Multiplying by a character is a translation of the four deficit labels, so it does not change TV. The signs supplied by the orientation bits and the fixed baseline are a character. Fourier inversion gives
`TV = max(max(A,B,C)/2, (A+B+C)/4)`.
For example after sorting A>=B>=C, if A>=B+C the four absolute deviations sum to 4A before the factor 1/8; otherwise they sum to 2(A+B+C).

For iid directions of probabilities p_i and m arms, the expected absolute coefficient of the character orthogonal to edge i is B_i^m, where
`B_i = 1 - sum_(j != i) p_j (1-b_j)`.
The joint TV against (same capacity law x independent uniform deficit) is the expected conditional TV. It lies between max_i B_i^m/2 and sum_i B_i^m/2. Its exponential base is therefore max B_i.

Put w_i=p_i(1-b_i) and c_i=1/(1-b_i), with c_1>=c_2>=c_3. Minimize the base by maximizing the sum of the two smallest w's at cost sum c_i w_i=1. The optimal weights can be ordered oppositely to the costs by swapping assignments: any strict inversion wastes cost. Excess in the largest weight gives no benefit, so the last two weights can be taken equal. The remaining line segment has endpoints w_1=0 and w_1=w_2=w_3. The values of the objective there are 1/(c_2+c_3) and 2/(c_1+c_2+c_3), respectively. Thus all three directions use equal effective weights if c_1<c_2+c_3; otherwise drop the most biased edge if the inequality reverses. At equality the segment is optimal for the exponential base.

## Exact finite optimizer with one biased edge

Take b_2=b_3=0, write b=b_1 and p=p_1, and let m>=2 be even. For fixed p the optimum has p_2=p_3=a=(1-p)/2 by convexity. Banks with both fair types present have zero conditional error. Banks with one fair type present give conditional TV b^{N_1}/2. With only edge 1 present it is max(1/2,(1+2b^m)/4). Hence
`TV = (a+pb)^m + (max(1/2,(1+2b^m)/4)-b^m)p^m`.
If b>=1/2 this increases away from p=0. When the coefficient of p^m is negative, divide the derivative by m*p^{m-1}: its positive part is smallest at p=1, and the resulting derivative there is still positive for b<1. For b<1/2 set delta=1/2-b and t=[delta/(1/2-b^m)]^{1/(m-1)}; differentiation gives the interior minimum p=t/[2(1+delta*t)]. It tends to 1/(3-2b) for fixed b<1/2. If b approaches 1/2 exponentially closely with -log(delta)/m -> lambda, the finite optimum tends to e^{-lambda}/2. At b=1/2 itself the optimizer is p=0 for every finite bank.

## Conflict with realized grid use

For equal fair probabilities a, the probability that a nonzero deficit asks for a missing edge is
```
[(1-p)^m + 2(p+a)^m - 2p^m - 2a^m
 - (a+pb)^m - (a-pb)^m + 2(pb)^m]/4.
```
If the biased edge is missing, both fair directions give a uniform deficit, contributing [(1-p)^m-2a^m]/4; monochromatic banks contribute no missing-edge deficit for even m. If a fair edge is missing, the other fair edge randomizes its direction, while the orthogonal character has magnitude b^{N_1}. The two choices of missing fair edge yield opposite signs for that bias at each occurrence of the biased edge, since their common vertices are opposite endpoints of that edge. Expanding the resulting binomials over mixed banks only gives the remaining terms.

For 0<p<1 and b<1 the exponential base of this risk is max(1-p,(1+p)/2), minimized in the interior at p=1/3. If instead the biased edge is dropped to optimize mixing with b>=1/2, grid-required risk tends to 1/4. All of these claims are about the specified random seam model, not arbitrary prime-gap data.
