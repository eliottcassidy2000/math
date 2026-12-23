# Cycle session 28/223 — 000184: Pfaffian lines and a tripartite tournament mixing clock

Start 157, current 184, next 185. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000184-pcp-by-determinants) uses rank-one lines to mix a matrix space while determinants remain affine on each line. Here is an exact alternating-matrix analogue, with a direct tournament interpretation in characteristic two. We do not claim a PCP theorem or improvement of its proof length.

Let W be the space of alternating n×n matrices over F_q, n≥2. Draw u,v independently uniformly from F_q^n and update X by R=u v^T−v u^T. This is rank ≤2 (including the zero move). Every nonzero rank-one alternating direction is impossible, but rank-two directions suffice.

## Pfaffian lines and the exact quadratic register
Every even principal Pfaffian of X+tR has formal degree at most one in t: by the Pfaffian expansion, any term using k≥2 entries of the update contains a principal Pfaffian of R of size ≥4, which vanishes by rank≤2. This is the alternating version of the source's determinant lemma.

In fact among all polynomials of total degree at most two in the independent alternating entries x_ij (i<j), the space of those which restrict to formal affine polynomials on every such line is exactly the span of constants, linear entries and the C(n,4) principal 4-Pfaffians. Dimension =1+C(n,2)+C(n,4). This holds over every field, treating degree formally even over F2.

Proof: the quadratic part Q must vanish on every decomposable direction u∧v. Evaluating on coordinate directions kills all square coefficients. Evaluating on e_i∧(e_j+e_k), with signed relabeling, kills every coefficient involving two edges sharing a vertex. The remaining terms are separated by their four-label supports. For i<j<k<l, write their three coefficients as c1,c2,c3 corresponding to x_ij x_kl, x_ik x_jl, x_il x_jk. Evaluate (e_i+e_k)∧(e_j+e_l) to obtain c1=c3, and (e_i+e_j)∧(e_k+e_l) to obtain c2=−c3. Therefore the unique surviving quadratic on each quartet is the Pfaffian x_ij x_kl−x_ik x_jl+x_il x_jk, which vanishes on all rank-two directions. Distinct quartet supports give independent coefficients. This exact degree-two classifier answers a restricted low-degree question; no assertion about all higher-degree functions is made.

## Exact Fourier spectrum
For an alternating coefficient matrix B, pair it with X by Σ_{i<j} B_ij X_ij. Fix a nontrivial additive character ψ of F_q. The Fourier eigenvalue of the random increment is

λ_B=E_(u,v) ψ(u^T B v)=q^(−rank B).

Indeed average over v first; the result is 1 precisely if u^TB=0, and zero otherwise by additive-character orthogonality. The rank is always even, so the second-largest eigenvalue is q^(−2), and the spectral gap is 1−q^(−2) independently of n. For the alternative chain conditioning R nonzero (u,v independent), subtract the D=(q+1)q^n−q dependent ordered pairs whose character value is 1, giving λ_B=(q^(2n−rank B)−D)/(q^(2n)−D). The first, unconditioned walk is the one considered below.

At q=2 the independent coordinates are a named tournament's arc-flip bits. Give vertex i the two-bit color (u_i,v_i)∈{00,01,10,11}. The update flips exactly the complete tripartite graph between the three distinct nonzero colors; 00 is isolated. Thus this is an actual 3+1 tetrahedral switch rule, not an analogy with a graph matrix. Full named tournament space is stationary uniform; the construction is not an automorphism of an arbitrary tournament.

Exact exhaustive Fourier verification for n=3,4,5 over F2: every coefficient matrix B and every increment were counted. Rank multiplicities respectively (1,7), (1,35,28), (1,155,868), with λ=1,1/4,1/16 as applicable. Every computed coefficient agrees.

## Constant gap but linear mixing time
The gap does NOT imply constant total-variation mixing. Starting at zero, a sum of t updates has rank≤2t. If C_q=∏_{j≥1}(1−q^(−j))^(−1), the number N_r of alternating matrices of rank r obeys N_r≤C_q q^[r(2n−r−1)/2]: choose the radical of dimension n−r via a Gaussian binomial and choose an alternating form on the quotient, without needing the exact invertible-form count.

For t≤n/2−c, the walk has corank≥2c. The uniform probability of that event is bounded by C_q Σ_{s≥2c} q^(−s(s−1)/2), so total variation is at least one minus this bound. Conversely Parseval gives χ² exactly Σ_{r>0 even}N_r q^(−2rt). At t≥n/2+c this is at most

C_q Σ_{r≥2 even} q^[−r(2c+(r+1)/2)].

Total variation is at most half the square root of that sum. Together these prove total-variation cutoff at n/2 with bounded window for fixed q as n grows, even though the Fourier gap is fixed. The mechanism is the rank capacity per physical move. A constant spectral gap or rapidly mixed low-dimensional statistic alone is not enough to certify a global tournament state.

## Three archive routes + peer
- [June S707 Pfaffian translator and cell-affine recurrence](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1): cell-affine invariants and multiplicative Hamiltonian counts differ. Here nonlinear Pfaffians become affine on a different, genuinely mixing 3+1 move family, with an exact quadratic classifier.
- [July THM-1455 odd/even Pfaffian characteristic coefficients](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): squared Pfaffians give the parity-pure characteristic polynomial of skew adjacency; unsigned tournament flip matrices over F2 use the same multilinear formulas but are not that ±1 skew matrix.
- [July S12 merged blue/black tripartite grid pairing](https://github.com/eliottcassidy2000/math/commit/475845195b48e0a70e8a9e0b35e82f310b1a3ee8): the old tripartition is a quotient classification. The present tripartition is a literal edge-update shape on named vertices, with a fourth isolated color.
- Shannon's latest simplex parity code has exact tetrahedron boundary repair. The current quadratic register is also one independent relation per quartet, but it is the rank-two line Pfaffian rather than a linear triangle parity. Mixing along all tripartite moves now has an exact global clock, not just a local repair tariff. No open Erdős problem, Collatz or Gilbreath conjecture is claimed resolved.
