# Binary clock algebra inside the delayed Rule 30 tournament

Use the delayed tournament labels, and read F_i(t)=R_t(t-i) from the arc from vertex i to the stage-t vertex, for t>=i. Fix the nonnegative initial tape to the single origin seed; the future center bits c_i can be arbitrary. Then F_0=1, take F_{-1}=0, and
\[
F_i(t+1)+F_i(t)=F_{i-1}(t)\vee F_{i-2}(t),\qquad F_i(i)=c_i .
\]
This is a recurrence of *clock functions* indexed by the vertex, not a recurrence of consecutive tape rows.

## Exact finite algebra

In characteristic two write B_k(t)=binom(t,k) mod 2. Lucas's bit rule gives
\[
B_k B_\ell=B_{k\ {\rm OR}\ \ell},\qquad \Delta B_{k+1}=B_k.
\]
The whole clock is thus a finite polynomial in the B_k. To integrate the right side, shift every basis index up by one, then set the constant by F_i(i)=c_i. The Boolean OR is x+y+xy, and multiplication of indices is bitwise OR. If D>=1 is the largest occupied index, the exact least period is 2^(1+floor(log_2 D)); constant clocks have period 1. Indeed the highest binary input digit appearing in the expansion cannot disappear: its difference polynomial has a nonzero coefficient, and the lower multilinear monomials are independent. This gives an exact polynomial reader for the period without advancing through the original two-wing tape. The fresh center bit changes only the constant in its own clock, so cannot change that clock's least period, although it may affect later clocks.

## Growth cannot double at four out of five steps

Put T_i=lcm of the least periods of F_0,...,F_i. Either T_i=T_{i-1}, or T_i=2T_{i-1}; in the latter case F_i is antiperiodic at shift T_{i-1}. This follows by summing its periodic right side over one block. Denote a clock doubling by 1, a stall by 0.

Once the starting common period is at least four, neither 111 nor 11011 can occur. To see the first, suppose two successive doubles take U to 2U to 4U, at rows i-1,i. The two halves, paired by shift 2U, of F_i OR F_{i-1} have XOR 1+F_{i-1}. The total parity of this derivative is therefore 2U+sum F_{i-1} over a period 2U, which is even because F_{i-1} is antiperiodic at shift U. Hence F_{i+1} stalls.

Moreover, the parity of F_{i+1} over the resulting period 4U is the sum of its derivative at even positions: this is discrete summation by parts modulo two, or follows by expanding the recurrence from the initial bit. Again pair the halves at shift 2U. The parity becomes U + the sum of F_{i-1} at even positions in one period 2U, which is U+U/2 modulo two by its antiperiodicity at shift U. This is zero for U>=4. If row i+2 doubles, then the same half-pairing argument, now using the even parity of F_{i+1}, forces row i+3 to stall. This rules out 11011.

Every five-step binary window with four doubles has either 111 or 11011. Before reaching period four there can have been at most two doubles. Consequently
\[
T_i\le 2^{3i/5+O(1)}
\]
uniformly over all center tapes. This is an upper bound, not a matching growth law. It has an immediate graph implication: all edges from the first i+1 marked vertices to later vertices factor through a time residue with at most 2^(3i/5+O(1)) classes. The newest fully labeled star still has enough information to recover the tape; this theorem instead prices the information in a fixed old bank of addresses.
