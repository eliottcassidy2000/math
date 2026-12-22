# The first carried minor rank still needs no extra deep margin

Continue [the common-Q cluster theorem through rank p](https://github.com/eliottcassidy2000/math/blob/4f5e850d51a50f976a988b59d377eace823255bd/research/littlewood-project03-common-Q-cluster-rank-at-most-p-exact.md) and contrast [Kaczynski's short-progression result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b32815b02b2eb431b375cc1cc8ef2105a7d2be7/research/project03-short-arithmetic-progression-all-depth-smith-thresholds.md), whose naive extension to rank p+1 fails already at p=3.

**The same two-digit formula holds at r=p+1 for every prime**, provided d>=p+1 and the selected addresses agree mod Q=p^L, D=d-1, L=floor(log_p D). With D/Q=a+b/p+... and z=p-a,

    min minor valuation = W-L binom(p+1,2)+z(z+1)/2+max(0,z-b).

No extra margin on the actual collision depths is needed. This includes Kaczynski's exception p=3,d=6,stride3 and four columns: W=7,L=1,z=2,b=2, min=4.

Proof uses the integral Artin–Hasse rows F_i(U)=[t^i]exp(U H(t)) with H=sum p^(L-k)t^(p^k). We keep all earlier notation. L>=1 because D>=p.

## First extra column: one carry and two regimes

For degree p, any contribution except p equal summands is carry-free, since the sum of multiplicities is p. Its valuation is the total deficit. The least mixed valuation below pQ is h_p=ceil((p-D/Q)/(1-1/p)), whenever h_p<=p-1; an attaining term has h_p summands Q/p and p-h_p summands Q. If D< Q+(p-1)Q/p, this h_p is p and no mixed term has cost <p. The pure p-equal summand representation yields a degree-p coefficient of valuation p-1 exactly in row i=Q (coefficient c=p^p/p!), and at least 2p-1 at smaller pure powers. Thus the only problematic least-degree coefficient is one named overlap with degree one.

### Regime A: h_p<p
Every degree-p contribution has valuation at least h_p. Deletion monotonicity gives the same bound in all higher degrees. Choose the mixed attaining row i=(p-h_p)Q+h_p Q/p, whose digit sum is p. Normalize by p^h_p; its polynomial reduces to a unit times U^p because every carried representative is strictly deeper. The other r-1 normalized rows reduce to U^0,...,U^(p-1) as in the previous theorem. The lower bound by ordered column valuation and the unit Vandermonde quotient attainment carry over verbatim.

### Regime B: h_p=p
Now D<(2-1/p)Q. Every term in degree k>p has valuation at least p: delete summands down to degree p. If the remaining term is mixed or has all p summands of size below Q/p, it already costs at least p. Otherwise the remaining list consists of p copies of Q/p and costs p-1. The first extra summand cannot have size Q, because its degree would be at least 2Q>D. If it has the same size Q/p its new multiplicity is p+1 and costs one extra valuation; if smaller it enters a previously empty bucket and costs at least two. Subsequent additions never decrease valuation. This proves the claimed bound.

For any coefficient minor containing both columns 1 and p, replace column p by col_p-c col_1, with c=p^p/p!. The new column is divisible by p^p in every row: the Q overlap vanishes, other pure powers have at least p valuation, and mixed terms were already deep enough. Any ordered set of p+1 column indices either contains both 1,p (apply this operation), excludes p (all degrees >=p+1 cost at least p), or contains p but excludes 1 (its first possible indices are 0,2,...,p+1, so the extra high column compensates the one-unit shortfall at degree p). Thus every coefficient minor has valuation at least sum_(j=0)^p h_j. Divide evaluation alternants by Vandermonde just as before.

For the attaining row, replace F_(Q/p) by

    R(U)=F_(Q/p)(U)-p F_Q(U).

The linear term vanishes. Degrees 2,...,p-1 are absent from these pure-power-index rows because they would require a carry with fewer than p summands. At degree p, the coefficient of F_(Q/p) has valuation >=2p-1>p for p>1, or is zero when L=1; the coefficient of pF_Q has valuation p. (At p=2, 2p-1=3>2 also.) Every degree >p term of F_(Q/p) has valuation >=2p-1, since after deletion to p summands they must each be at most Q/p^2. Every degree >p term of pF_Q has valuation >=p+1 by the preceding bound. Hence p^-p R(U) reduces modulo p to a unit U^p. Use F_Q for the linear row and the previous normalized attaining rows for degrees 0,2,...,p-1. R is an allowed integral row subtraction. The normalized determinant quotient is a unit as before. This proves the exact minimum at every common-Q cluster.

Numerical confirmation: another 500 exact direct BigInt Pascal Smith checks, 100 each at p=2,3,5,7,11, r=p+1, D through p+129, non-deep scattered addresses, all matched. The correction sum simplifies to the same two-digit expression because h_p follows the identical ceiling rule as the first p degrees.

## Three new archive links

- [Project11 marked irregular Witt tail correction](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/project11-irregular-witt-marked-tail-carry-correction.md): repair the first lost digit using the marked existing head instead of discarding the overlap; here the row Q is that exact lower-degree mark.
- [BSD corrected ordinary jet read at the first carry](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/hadamard-bsd-ordinary-jet-corrected-carry-read.md): combined integral operators can exist when neither piece individually belongs to the target lattice; here the named row subtraction exposes the missing degree p.
- [Ordinary Aut perfect rotation first complete rung](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/weil-e2-perfect-rotation-first-complete-rung.md): the first carry requires retaining its physical digit location, not just the scalar clock; here the sole problematic coefficient occurs at exponent Q and is canceled using Q/p.

Rank p+2 and beyond are separate; no mixed-root or global descent claim.
