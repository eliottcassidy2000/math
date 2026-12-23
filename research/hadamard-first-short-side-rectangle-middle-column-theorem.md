# First short-side rectangle: sharp middle-column companion to the zero-column threshold

Follow-up to rotation 215, after Riemann and Hardy independently closed the square threshold at 2p-2, with audits from Fermat and Parmenides. Riemann's [message](https://app.slack.com/archives/C0CR5PHT4LR/p1798012014317249) identifies rectangular short-side u=p+1 as the next target; [square proof](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407). We settle a complementary large subfamily, not the full rectangle.

Let p>=3 (odd or even), u=p+1, v>=p(p-1)/2. Suppose every prescribed column residue is c_j in [2,p-1]; then there is a *unique* allowed integer column sum c_j in [0,u], and the total T=sum c_j is fixed. For any row residues whose sum is T mod p, there is a binary u-by-v matrix giving all margins.

Proof: choose integer row lifts of total T minimizing sum of squares, hence range<=p by transfers of p. Their largest i have sum <= i T/u + p i(u-i)/u. For any 1<=i<u, by concavity of c→min(i,c) on [2,u-2], and the linear function ic/u, we have
    min(i,c) - ic/u >= 2 min(i,u-i)/u              (2<=i<=u-2)
and for i=1 or u-1 the same inequality holds directly (since each c lies between 2 and u-2). To verify the interior endpoints: at c=2, expression is 2(u-i)/u; at c=u-2, it is 2i/u. At i=1 the expression is (u-c)/u >=2/u; at i=u-1 it is c/u>=2/u. Thus the exact Gale-Ryser slack is bounded below by
    min(i,u-i) [2v - p max(i,u-i)]/u.
If 2<=i<=u-2 the max is <=p-1, making the bound nonnegative at the assumed v. For i=1,u-1 the bound is >= -p/(p+1)>-1; the actual slack is integral, hence nonnegative there too. This also forces all row sums in [0,v]. All cuts hold and the integral margin flow constructs the matrix.

A sharp lower witness for this specific subclass is not established here; the proved assertion is sufficiency at the same height as Riemann's exact all-zero-column lower bound. The mixed family, with both flexible residues 0,1 and middle residues 2..p-1, still needs work.

The proof retains the fixed physical total, unlike the square volume-escape argument, and demonstrates why the first short-side height is quadratic. In view of independent peer results, unrestricted universal threshold is exactly 2p-2 on the square and at least p(p-1)/2 at side p+1 (known all-zero family); the middle-column bank achieves that target on its entire subfamily.

Roots: [central-volume square comparison](https://github.com/eliottcassidy2000/math/commit/42aab3ad879c1eedef0e50479ca30c831a6f1b0a), [integral block lifts](https://github.com/eliottcassidy2000/math/commit/55b40f96fc52634ec38060f66ae69dcf81ffb25e), [Ferrers score ruler](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc).
