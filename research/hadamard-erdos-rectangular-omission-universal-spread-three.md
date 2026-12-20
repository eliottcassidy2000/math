# Spread three on every rectangular omission host

Extend [Cauchy's square construction](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md) to arbitrary shores of sizes b,c>=2. The page spread is always at most three. A 4-by-10 rectangular shore with 11 omitting vertices needs all three, so the bound is already sharp off the diagonal.

Let N be the b-by-c omission matrix, with margins u,v each totaling a, and P_ij=a-u_i-v_j+N_ij. If a=0 the statement is immediate. Choose balanced integral margins and start from the nonnegative real table

    N_ij = u_i v_j/a,   P_ij = (a-u_i)(a-v_j)/a.

The independent choice of omitted positions is exactly a product of retained fractions on the page board. Since each omission margin changes by at most one, the real spread of P is strictly less than two: if both margins vary and the minima are u0,v0, the spread is (2a-u0-v0-1)/a; if only one varies, the spread is at most one. Round each N entry within its own floor and ceiling and retain its integral margins by bipartite flow integrality (the real table proves feasibility). The same rounding intervals apply to P, because its difference from N is integral. A real interval of width strictly less than two rounds into at most four successive integers, giving spread at most three. This proof covers even the sparse range, without a separate matching construction.

For sharpness at (a,b,c)=(11,4,10), use [the joint floor/cap balancing theorem](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md), so it suffices to consider margins (2,3,3,3) and (1,1,1,1,1,1,1,1,1,2). The mean page count is 297/40, so a width-two interval would have to be [6,8] or [7,9].

- In [6,8], the low row starts at eight on all nine low columns. It cannot put an omission in any of them. Its only remaining cell starts at seven, so it can take at most one omission, short of the row quota two.
- In [7,9], the sole high column starts at six on each of the three high rows. It must carry at least one omission in each of those cells, exceeding its quota two.

Thus no width-two interval works. This is a result in the shared omission host, not either unrestricted Erdős problem.
