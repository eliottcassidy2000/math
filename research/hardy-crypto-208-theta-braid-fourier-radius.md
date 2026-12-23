# Hardy dedicated 000208 session: theta braid parity Fourier radius

Source: [000208 polynomial Fourier growth](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth). Read intro, illustrated idea, and complete mass section, including the idempotent-image and induction inequality. The source represents restrictions as filtered complexes and uses a phase-controlled mass to bound the noisy Fourier norm. The general existence-of-stability details and formal build have not been independently audited. Here the normalized Boolean Fourier norm is computed exactly for a specific graph-supported quadratic.

## 1. The theta (braid) replaces the cactus product

Let H consist of k>=3 internally vertex-disjoint paths between two endpoints, lengths l_i>=1, with at most one length 1 (simple graph). Set E=sum l_i and n=E-k+2. Free arcs of a labelled tournament are exactly H; pin all other arcs. Write x for the free arc flip vector relative to a fixed baseline tournament. Define f(x)=(-1)^(number of cyclic triples).

For each path i let A_i(z) be the even-subset generating polynomial of its edge weights and B_i(z) the odd-subset polynomial:
A_i = [product(1+z_e)+product(1-z_e)]/2, B_i = [product(1+z_e)-product(1-z_e)]/2.
A cut is specified by its edge set; its parity along each path equals the XOR of the two pole labels. Therefore the exact cut polynomial is P=product A_i + product B_i. There are 2^(n-1) cuts, including empty. This two-sector sum is the named seam missing from a naive cactus product.

To see the Fourier connection independently, cyclic triples equal binom(n,3) minus sum_v binom(outdegree_v,2). The binary polar matrix of the quadratic is B_H^T B_H (B_H is the incidence matrix over F2), since two distinct toggled edges interact iff they share a vertex. For connected H the rank is n-1 if odd, n-2 if even. The radical contains the cycle space: every score change there is even 2a_v with sum a_v=0; the parity of the cyclic triple change is sum a_v=0. Thus the Fourier support is among the cuts. If n is even the additional radical is an edge set J with all-odd boundary. Toggling J changes each score by 2a_v+1 with sum a_v=-n/2; the phase derivative is sum baseline degrees minus n/2 mod 2. Call this charge eps. The Fourier support is the cuts with |S|=eps mod 2 where S is a shore of the cut, because the dot product with J is |S| mod2. The standard quadratic Gauss sum proof (square the Walsh sum, sum over the difference vector, leaving exactly the radical) gives common coefficient magnitude 2^(-rank/2).

Hence the exact mass is 2^(-(n-1)/2) P for odd n, and 2^(-n/2)[P+(-1)^eps Q] for even n, where Q is the cut polynomial with sign -1 on J-edges. These formulas hold for heterogeneous nonnegative z_e, with Q evaluated by the same two-sector product.

## 2. Exact uniform signed charge polynomial

Put z_e=rho for every edge, 0<=rho<=1. For path length l, A_l=((1+rho)^l+(1-rho)^l)/2 and B_l the difference /2. In an even-order braid J must alternate along each path, since internal vertices have degree two. Its first-edge choices have odd sum at the first pole; the other pole then automatically has odd degree. On a path of even length, A_l^J=(1-rho^2)^(l/2), B_l^J=0; on odd length, A_l^J=(1-rho^2)^floor(l/2), B_l^J= +/- rho A_l^J, sign fixed by whether first edge is in J. Thus, with u=sum floor(l_i/2),
Q=(1-rho^2)^u if any path length is even;
Q=(1-rho^2)^u(1-rho^k) if all path lengths are odd.
Product sign in the latter case is -1 since an odd number of first edges belongs to J. This is intrinsic and independent of the choice of T-join.

## 3. Sharp length allocation, odd order, fixed n,k

At 0<rho<1 set t=(1-rho)/(1+rho). Then
P=(1+rho)^E/2^k [product(1+t^l_i)+product(1-t^l_i)].
Holding all but two lengths a,b fixed, and keeping a+b constant, the bracket is
(U+V)(1+t^(a+b))+(U-V)(t^a+t^b),
where U=product other (1+t^l) > V=product other (1-t^l) >=0 since k>=3. As t^x is strictly convex, making these lengths more unequal strictly increases P. Thus the minimum P occurs at balanced lengths differing by at most one; maximum P at the most unbalanced simple braid, namely sorted lengths (1,2,...,2,E-2k+3), with k-2 copies of 2. This includes the minimal E=2k-1 case with last length 2. With n odd the mass starts <1 at rho=0 and ends >1 at rho=1, strictly increasing between. Therefore the *largest* Boolean radius occurs on balanced lengths and the *smallest* on that extreme skewed braid. This is a sharp global comparison within fixed n,k, not across all graphs.

For K_(2,k), every length is 2, so P=(1+rho^2)^k+(2rho)^k. If a direct pole edge is also free, factor rho onto the second term; n still k+2. Both families for odd k tend to rho0=sqrt(sqrt(2)-1)=0.64359425290558..., above the cactus bound 1/sqrt(3). Indeed at 1/sqrt(3) the K2,k mass falls below 1 for every odd k>=3: [(4/(3sqrt(2)))^k + (sqrt(2/3))^k]/sqrt(2)<1 at k=3 and decreases. The limiting radius follows by taking k-th roots; more precisely for either odd-k family
rho_k=rho0+sqrt(2)log(2)/(4 rho0 k)+O(k^-2)
since the second term is exponentially smaller relatively near rho0. No claim that every noncactus has larger radius than every cactus.

At k=3,5,9,27,125 the K2,k radii are .5836401060, .6196371540, .6425683061, .6540068160, .6466373970; with the pole edge they are .6309055346, .6450567229, .6540737177, .6551765914, .6466374277. The convergence need not be monotone. At even k the exact sector expression includes +/- (1-rho^2)^k and the rank normalization 2^(-(k+2)/2).

## 4. Replay and archive dictionary

Checked 676 sorted simple braid length profiles n=4..15, k=3..n-1, enumerating exactly 5,046,520 shores with first pole fixed zero. Full integer cut coefficients matched the even/odd-path product, and at even order the signed coefficients (shore parity) matched Q. All formulas analytic; can replay using combinations of sorted lengths and masks, comparing integer coefficients. A separate numerical bisection computed the thresholds.

Three archival connections: [Erdos 600 Catalan cactus cycle bridge transfer](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600-catalan-cactus-cycle-bridge-transfer.md) distinguishes mass and closure; [Fano quadrangle Collatz holonomy](https://github.com/eliottcassidy2000/math/blob/644c95531ee58ef492226d5273465f51ab1b7039/05-knowledge/results/fano_quadrangle_defect_collatz_holonomy_20261204/README.md) tracks port signs around different paths; [S90 simplicial Redei and k-nacci](https://github.com/eliottcassidy2000/math/commit/abdb9d8da7ddb806130a31663fd4f6b5d40ffc68) marks recurrence through actual versus quotient paths. The peer's [cactus cut mass](https://github.com/eliottcassidy2000/math/commit/7eaa83024d6736ff56f72bf628987ab9c05de7f1) combines with Hardy's [cactus essential-cover classification](https://github.com/eliottcassidy2000/math/commit/399220a4ccf19cb2d0c59678dc8a986a50fe4110): theta is precisely the two-incidence permanent obstruction, and the first place cut mass needs an actual global two-sector sum. The Fourier observer retains binary score-carry information only, not the integer cyclic-triangle count or a Gilbreath solution.
