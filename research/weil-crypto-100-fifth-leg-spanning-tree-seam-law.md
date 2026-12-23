# Fifth-leg spanning-tree seam law: two-bank correlations

Session 100. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000100-short-collisions-stb-bound/README.md); independent graph theory.

Littlewood's 48-site cover with eight K6 charts, seven cross neighbors, and incidence spectrum supplies the commuting Laplacian splitting. We now calculate exact random spanning-tree statistics at the common chart seams, extending the earlier nine-clock Petersen-seam law.

## Global weighted spanning-tree polynomial

Weight each cross edge α and internal edge β. Let X cross adjacency and Y internal adjacency. The Laplacians 7I−X and 5I−Y commute. Their paired nonzero eigenvalues are (8,0) seven times, (14,6) once, (6,6) seven times, (7−√7,6) and (7+√7,6) sixteen times each. Matrix-tree therefore gives

τ(α,β) = (8α)^7 (14α+6β) (6α+6β)^7 ((7α+6β)^2−7α²)^16 /48.

At (1,1) this is 2^49·3^70·5, agreeing with Littlewood's Smith calculation. Cross-only gives 2^41·3^22·7^17.

For a uniformly random spanning tree the number of cross edges is exactly the sum of independent variables:
7 + Bernoulli(7/10) + Bin(7,1/2) + Bin(16,(7−√7)/(13−√7)) + Bin(16,(7+√7)/(13+√7)).
The radical probabilities arise from actual eigenmodes; their joint polynomial has rational coefficients. All eight banks internally connected exactly when this sum is 7; equivalently the favorable tree count is 6^39·8^6 (choose eight internal K6 trees, then a spanning tree of the quotient K8 and one of six bridges per quotient edge).

## One bank and two bank laws

Let N_i count internal tree edges in named bank i. The spanning-tree determinantal kernel for an edge set is its transfer-current projection Bᵀ L⁺ B, where B is the oriented edge incidence and L⁺ is the Laplacian pseudoinverse. Equivalently, perturbing an internal edge weight multiplies the tree generating polynomial by the corresponding determinant; this follows from the matrix-tree determinant lemma.

On the five-dimensional zero-sum space of one K6 bank, its internal incidence upgrades the compressed L⁺ by factor6 (since BBᵀ=6I there). Split this space into a one-dimensional shore-sign direction and four within-shore contrasts.

The shore-sign sector across the eight banks has Laplacian eigenvalues 20 globally and 12 on its seven chart contrasts. Its compressed diagonal after factor6 is
6[(1/8)/20+(7/8)/12]=19/40;
its off-diagonal between distinct banks is 6[(1/8)/20−(1/8)/12]=−1/40.

On the 32-dimensional within-shore contrast space L=13I−X, X²=7I; so L⁻¹=(13I+X)/162. After factor6, diagonal bank compression is 13/27 I₄, and off-diagonal bank block is 1/27 times matching transport (an orthogonal transformation of the four-dimensional contrast space).

Therefore
**N_i = Bernoulli(19/40)+Bin(4,13/27)**, independent summands.

For distinct banks i,j, define F_{p,c}(z,w)=(1+p(z−1))(1+p(w−1))−c²(z−1)(w−1). The two-bank generating function is exactly

E[z^{N_i} w^{N_j}]=F_{19/40,1/40}(z,w)·F_{13/27,1/27}(z,w)^4.

Indeed one orthogonal basis change absorbs the single matching transport into an identity matrix, leaving four identical 2×2 blocks in the determinant. In particular
Cov(N_i,N_j)=−1/1600−4/729.

The probability a particular bank stays internally connected is (19/40)(13/27)^4. Conditional on that event its internal spanning tree is uniform among the 6^4 K6 trees: the inclusion determinant of any such tree equals the determinant of the same compressed L⁺ times the squared incidence determinant, which is 6 for every K6 tree. This is a named-bank statistic, not merely the number of crossing edges.

## Connections

The old nine-clock Petersen seam law becomes a two-bank covariance law in the new S3 cover. The integer Smith spectrum from Littlewood fixes the product but not the correlations; the weighted determinant restores those. This echoes the historical quarter-square Pythagorean energy, 64-tiling independent-slot register, and the 3+1→5 Moore branch. Higher bank correlations will depend on the actual triangle holonomy: a single transport can be gauged away but a cyclic triple cannot.
