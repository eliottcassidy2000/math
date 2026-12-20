# A quadratic two-quota Pascal block has a sharp one-column jump

The [few-relations Pareto rule](https://github.com/eliottcassidy2000/abstract-structures/blob/19a3fd6ce4d55203bcb00847bb493614a0e8eb0b/abstract-concepts/gilbreath-fragment-joint-budgets-sparse-relation-front.md) retains unsupported feasible vectors. Here even a genuinely quadratic, unweighted binary word shows the complementary obstruction: scalar and convex tests can certify a **nonexistent** compromise, with error growing linearly in block size. An explicit family allows the whole joint menu to be computed without Pareto enumeration.

Let m be a power of two, and read two aligned blocks of P=2m addresses each as a single quadratic word B(z,y,x)=zy, where z identifies the block, y is its highest address bit, and x is the remaining low address. Feed the **same** initial t-column Pascal bank into the two blocks and count ones in each. This is a legitimate binary-plateau pattern: the finite Pascal evaluation from a starting reversed binary row to a same-length facing tape is lower triangular with diagonal one, hence any prescribed finite binary tape can be realized on a synthetic binary row. No claim is made that the input comes from consecutive primes.

## Exact rectangle per quotient weight

For m<=t<=2m write u=t-m. Lucas's theorem expresses every legal phase as f(y,x)=a(x)+y c(x), with a arbitrary and c in the u-column Pascal bank on the m low addresses; for u=0 set c=0. Put h=wt(c). If c(x)=0, the address pair contributes (0,1) or (2,1) to the two counts. If c(x)=1 it contributes (1,0) or (1,2). Varying a independently therefore gives the entire rectangle lattice

    (h+2i, m-h+2j),  0<=i<=m-h, 0<=j<=h.

Its one maximal point for two lower quotas is (2m-h,m+h). Distinct h give incomparable upper corners, so this is exactly the upper Pareto frontier as h varies.

For u>0, let d=m/2^floor(log2 u). The exact attainable weights h are 0,d,2d,...,m. To see this, compress repeated low-address residues to width q, the least power of two at least u. When q=u, all bits there are free. Otherwise all permitted monomials have even weight on q addresses and every independent pair of opposite high addresses is a legal flip (because all functions of the lower bits are available). This gives every even reduced weight and only those. Repeat by m/q to restore the full count. This is the unweighted special case of the [sharp bank spacing argument](https://github.com/eliottcassidy2000/math/blob/3d9c6b222b8c8bec4243c2d70905b77dfd2ba38c/research/nemenyi-gilbreath-pascal-bank-sharp-score-spacing.md).

So to meet two lower quotas U,V, clip [V-m,2m-U] to [0,m] and test for a multiple of d; at u=0 test for 0 alone. This is exact despite the two counts not having a fixed sum throughout the bank.

## The one-column jump

For m>=2 and t=m+1, the quotient c can only be constant. The two upper corners are (2m,m),(m,2m). Every positive weighted maximum equals the one with the full t=2m bank, since the full upper frontier lies on the segment between those corners. The convex hull therefore claims equal quotas 3m/2, while the legal equal quota is only m. In fact the whole convex hull is the same for t=m+1 and t=2m: at t=m+1 the two rectangle lattices already give the four vertices (0,m),(2m,m),(m,0),(m,2m) of that hull; every other rectangle obeys m <= X+Y <= 3m and |X-Y|<=m, which bound this same diamond. At t=m+2 a half-populated quotient becomes legal and the equal maximum jumps to 3m/2. On 64 residues per block this is a jump from 32 at 33 columns to 48 at 34. There is no additional change in convex data.

## Weighted twin

If each pair has the same nonnegative weight beta_x in both blocks, replace m by B=sum beta_x and h by H=sum beta_x c(x). At fixed c the simultaneously attainable upper corner is still (2B-H,B+H), because the two types of pairs grant independent choices of a(x). Thus quota feasibility is exactly an interval test on a **single weighted quotient score**. Without treating the two blocks as complements, the sharp spacing bound at width m supplies a sufficient clipped interval width beta_max m / 2^floor(log2 u), for u>0. If the two cells or blocks price a pair differently, the simultaneous upper-corner argument needs a separate test.

Exhaustive comparison: 131,346 legal phases across P=2,4,8,16 and all m<=t<=2m; 3,099 exact pair-membership tests. This concerns binary block credit, not separate nonlinear stopping times or a prime-adjacency or renewal theorem.
