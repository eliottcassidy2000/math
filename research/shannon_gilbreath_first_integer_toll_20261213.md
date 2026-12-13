# The first integer toll of a Gilbreath wall certificate

This is a cap-free inverse certificate. The boundary signature is a binary word b=(b_0,...,b_r) of proposed normalized half-gap wall values over r+1 consecutive times. Propagation of parity alone determines b from the top row independently of whether the actual wall is binary. The reverse problem asks what right-hand entries can occur if those times really are binary.

Write Y_j(i) for the entry in column j at time i, with i+j<=r and Y_0(i)=b_i. The rule is |Y_j(i)-Y_{j-1}(i)|=Y_{j-1}(i+1). Thus from parents A,B one chooses A+B or, if A>=B, A-B. The alternatives carry the same marked K4 XOR parity but differ by an integer toll 2B, not by a free switch of sign. Zero toll choices count as the same value.

Let M_0(i)=b_i and M_j(i)=M_{j-1}(i)+M_{j-1}(i+1). The largest possible Y_r(0) is M_r(0)=sum_i binom(r,i)b_i, attained by all additions. For a legal branch assignment let d_j(i) be 0 at an addition and 2Y_{j-1}(i+1) at a subtraction. Unrolling the difference from M gives the exact nonnegative identity

    M_r(0) - Y_r(0) = sum_{j=1}^r sum_{i=0}^{r-j} binom(r-j,i) d_j(i).

In particular the maximum determines the entire reverse cone: all terms in the sum have positive multiplicity, so every toll must be zero.

## Exact second-largest right entry

Scan the pure addition cone. For every (j,i) with M_{j-1}(i)>=M_{j-1}(i+1)>0, price the single change by

    2 binom(r-j,i) M_{j-1}(i+1).

If this list is empty, the maximum is the only possible right entry. Otherwise let g be its minimum. The second-largest attainable right entry is exactly M_r(0)-g.

Proof: a cone differing from M must have a first positive toll, choosing the smallest column j containing one. Both parents at that site are still on the addition cone. This first toll already pays at least g in the nonnegative identity. Conversely, change one cheapest eligible site and use additions everywhere else. This is legal and pays exactly g. The result also applies to any nonnegative integer wall word.

For b=001100 the pure addition bound is 20. The lowest first toll is 2, and there is a further hole at 16: the exact attainable set is {0,2,4,6,8,10,12,14,18,20}. A short check for the hole: the only possible first toll costing at most 4 is 2 at (j,i)=(3,2). It changes the column-3 row from (4,6,4) to (4,6,2). The next column then has at most one eligible positive toll, and it costs 4; the final column costs at least 8 for a positive toll. Hence the total cannot be 4. The full set follows by the finite reverse recursion above. Replaying the largest and second-largest formulas against all reverse cones for all 510 nonempty binary words of length at most eight found no exceptions.

## Use on the infinite prime tape

Run the test at any time t and any width r. The wall parity word b is supplied by the Pascal XOR chart, without any assumption about the integer wall heights. If the actual right entry falls above the ceiling, in the sharp first gap, or in any further excluded value, some left-wall height on [t,t+r] is not binary. More known entries inside the cone can be imposed before the same recursion, so the certificate can adapt without demanding a global cap. An entry passing the test says only that it can be glued to some binary wall; it says nothing by itself about the actual prime array. This is a reverse feasibility test, not a prime cancellation theorem.

Start from [the marked K4 contact chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) and [Euler's reset-block atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc). The two perspectives test different projections: forward first arrival with a cap and backward first toll with no cap.
