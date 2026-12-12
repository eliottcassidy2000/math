# Exactly when four integer Gilbreath rows cancel their three interior taps

[Ramanujan's signed two-row observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797062167541979) is exact: on a peak or valley, the two paths from the middle input cancel and the result is the absolute endpoint difference. Iterating this shortcut needs more care. There are strict chambers with cancellation but without the proposed raw zigzag, and alternating both the raw and doubled-stride comparisons is not sufficient.

Let T be adjacent absolute differences, and take five real inputs x_0,...,x_4. Assume all ten adjacent comparisons used in T^4 are strict. Write s_0,...,s_3, t_0,...,t_2, u_0,u_1, v for the signs of (right minus left) in the four successive comparisons. A chamber fixes those signs. On that chamber, the depth-four apex is a signed linear form. The following give the **exact chamber-wise endpoint shortcut** T^4(x)=|x_4-x_0|, i.e. no interior coefficient:

1. u_0=-u_1, s_0=-s_1, s_2=-s_3, and t_0 s_1=t_2 s_2.
2. u_0=u_1, s_0=s_1=-s_2=-s_3, and t_0=t_2=-t_1.

No condition on the final sign v is necessary. This classifies identities on open chambers, not isolated equalities on exceptional inputs or ties.

## Proof

A two-step output at j is
`y_j=t_j[s_j x_j-(s_j+s_(j+1))x_(j+1)+s_(j+1)x_(j+2)]`.
The apex is v times the linear combination X times the bracket at 0, Y times the bracket at 1, and Z times the bracket at 2, with X=u_0 t_0, Y=-(u_0+u_1)t_1, Z=u_1 t_2. Thus the three middle coefficients, ignoring the common final sign, are

    -X(s_0+s_1)+Y s_1
     X s_1-Y(s_1+s_2)+Z s_2
     Y s_2-Z(s_2+s_3).

If Y=0 the first and third constants force the two end pairs to cancel, while the second gives t_0 s_1=t_2 s_2. Otherwise Y=±2. The first and third constants then force s_0=s_1, s_2=s_3, and X=Z=Y/2. Substitution in the second gives s_1=-s_2. The sign constraints are exactly case 2. The endpoint coefficients each have magnitude one because there is only one extreme path on each side, and they sum to zero since a common offset changes no difference. The literal output is nonnegative, giving the stated absolute value.

## Examples, and the odd-prime consequence

The word (1,4,6,1,0) has successive rows (3,2,5,1), (1,3,4), (2,1), (1). Its raw comparisons are ++--, and together with the signs in the next rows this is case 2. Both levels contribute nontrivial signed coefficients; they cancel across the four-layer matrix rather than in each separate two-row block.

In the other direction, (3,7,4,5,0) has alternating raw comparisons, and its stride-two subsequence (3,4,0) alternates too. Nevertheless its successive rows are (4,3,1,5), (1,2,4), (1,2), (1), whereas the endpoint difference is 3. Taking the stride-two subsequence after collapsing local comparisons would use the wrong parents. The examples are gap arrays, not claimed actual consecutive-prime patterns.

For any strip on which each five-window passes case 1 or 2, a row-four value divisible by an odd prime ell implies x_(i+4)=x_i mod ell for that window. If all such windows pass and their row-four values are divisible by ell, the raw half-gaps are 4-periodic modulo ell over the strip. Over ell full periods the corresponding prime coordinates at a fixed phase would meet every residue unless the length-four stride sum vanishes modulo ell, as in Ramanujan's argument. This gives a corrected local gate for that sieve test and enlarges it beyond the raw zigzag. It does not conclude that any actual prime strip has these signs.

The useful structural dictionary is a product of four signed two-diagonal matrices: sign is the comparison orientation, and a coefficient is a signed path count across the triangle. Modulo 2 all signs disappear and the depth-four cancellation is automatic by Pascal. An odd-prime or integer argument requires the actual chamber test; path cancellation is not a property of the unmarked parity matrix.

## Exact replay

Enumerated all 11^5 words over 0,...,10; 29,904 were strict throughout. Propagating the five integer basis vectors through the signed comparison maps agrees with the two-case test on all of them: 7,464 have no interior tap, including 616 in case 2.
