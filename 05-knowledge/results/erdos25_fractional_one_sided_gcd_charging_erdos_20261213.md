# Erdős #25: fractional one-sided charges for compatible gcds

**Restricted theorem.** Let $m_i$ be distinct positive moduli, and exclude one class $a_i\bmod m_i$ for $n\ge T_i\ge m_i$. Two distinct indices are compatible if their congruences meet, and their label is $g_{ij}=\gcd(m_i,m_j)$. Suppose for each finite subfamily there are nonnegative marks $h_{i,g}$, indexed by actual compatible pair gcds at $i$, with
$
h_{i,g_{ij}}+h_{j,g_{ij}}\ge1,\qquad
\sum_g h_{i,g}\le D
$
for one constant $D$. Then the survivor set has logarithmic density equal to the unactivated profinite Haar survivor mass. If the physical moduli have counting function $o(X)$, it also has natural density with this value. The marks need not be consistent among finite subfamilies. No bound on the number of labels at any one rule is assumed. In the integral version orient each compatible pair toward its payer and count only the distinct labels paid at that endpoint. The theorem is not a solution to unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

This transfers the marked incidence idea from the [joint Pascal comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c24c814e9a655394acca057af17fd2c543f6e23f/concepts/guarded-computation/gilbreath-uncapped-joint-pascal-debt.md): a shared constraint can be assigned only to the observations where one uses it, rather than billed at both ends. The number-theoretic input is the [prior bounded compatible-gcd argument](https://github.com/eliottcassidy2000/math/blob/02e77981f87c4c84de3165a8813426a22503ec6b/05-knowledge/results/erdos25_compatible_gcd_diversity_density_erdos_20261213.md), in which both endpoints were marked; the older [tournament poisoning graph](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970) distinguishes a charged oriented interface from mere adjacency.

## 1. One-sided second moment

Condition on a single accepted class $z\bmod P$ of a finite prefix. Each retained rule has reduced modulus $q_i=m_i/\gcd(P,m_i)$ and conditional cylinder $C_i$. Any compatible conditional pair was compatible originally. Its reduced gcd is $g_{ij}'=g_{ij}/\gcd(P,g_{ij})$, so marks may continue to use the original label: all neighbors of $i$ with that label and compatible in this class share the same reduced modulus-$g_{ij}'$ face containing $C_i$.

Assign one rule to each actual late hit up to $X$ in this class. Write $c_i$ for the mass assigned, normalized by $P/H_X$ times harmonic weight, or $P/X$ times the count. On the conditional Haar space, $Z=\sum_i c_i q_i 1_{C_i}$ has mean $\alpha=\sum_i c_i$ and is supported on Haar mass $\beta$. The second moment is
$
\mathbb E Z^2=\sum_i q_i c_i^2+
2\sum_{\{i,j\}\,\mathrm{compatible}} c_i c_j g_{ij}'.
$
At a fixed $i,g$, let $S_{i,g}$ be the sum of $c_j$ over the corresponding other neighbors in the conditional system. Crucially the neighbors need not also mark $g$. Their assigned hits are distinct, lie in one class mod $P d$ where $d=g/\gcd(P,g)$, and are at least $d$ because each activated $m_j\ge g$. Therefore $d S_{i,g}\le K_X$, with $K_X=1+P/H_X$ for harmonic weights. The same bound gives $q_i c_i\le K_X$ on the diagonal. Multiplying each pair by its two marks and summing yields
$
\mathbb E Z^2\le K_X\left(\alpha+2\sum_i c_i\sum_g h_{i,g}\right)
\le K_X(1+2D)\alpha.
$
Cauchy gives $\alpha\le K_X(1+2D)\beta$. All original marks are reused after conditioning, so even collisions among reduced faces cannot increase the mark budget.

For the natural-density variant, if $N(X)=o(X)$, take $\rho_X\to\infty$ so slowly that $\rho_X N(X)/X\to0$; moduli $m_i>X/\rho_X$ contribute total normalized count at most $\rho_X N(X)/X$, since $T_i\ge m_i$. For retained rows, $q_i,d\le X/\rho_X$. The count capacity in one class of step $Pd$ now gives $K_X=1+P/\rho_X$. With $P$ fixed, take $X\to\infty$, average the bound over accepted classes, and let the finite prefix grow. The Haar measure of the full union outside the prefix tends to zero by continuity from below. Finite prefixes are periodic after finitely many exceptions and give the opposite inequality. The unactivated union therefore has the same limiting mass as the actual delayed union in the stated senses.

## 2. A finite dual and an exposure-dependent version

For a finite compatible graph, label its edges by their actual gcds. The optimal $D$ is also the maximum $\sum_e y_e$ over nonnegative edge weights satisfying
$
\sum_i \max_g \sum_{\substack{e\ni i\\g_e=g}}y_e\le1 .
$
Indeed, dualize the pair inequalities with $y_e\ge0$ and the vertex budgets with $\lambda_i\ge0$. The $\lambda_i$ sum to 1, and $\lambda_i$ dominates the incident weight separately at each label; eliminating them gives the display. Empty maxima are zero. Thresholding fractional marks at $1/2$ gives an integral payment scheme with at most $2D$ labels per vertex. Thus the correct obstruction is simultaneous concentration **by label**, not the total incoming graph degree.

For actual witness loads $c_i$, one may instead minimize $J(c)=\sum_i c_i\sum_g h_{i,g}$. This decomposes into a $c_i$-weighted fractional vertex-cover problem for each edge label (and further by each residue face). The proof gives directly $\alpha^2\le K_X\beta(\alpha+2J(c))$, even when the worst vertex budget is unbounded. For instance a uniform estimate $J(c)\le C\alpha\beta^{-\theta}$ with $0\le\theta<1$ for the chosen witnesses would suffice: conditional leakage is at most $K_X(\beta+2C\beta^{1-\theta})$. Averaging uses concavity over the prefix classes, and the outside-prefix Haar mass tends to zero. No such uniform price is asserted for arbitrary systems.

## 3. Strict scope and a barrier

For each $j\ge2$, choose a finite core of $j$ distinct odd primes $p_{j,k}$, disjoint across groups, with $\sum_{j,k}1/p_{j,k}<\infty$. Write $d_j=\prod_k p_{j,k}$. Away from the cores choose pairwise disjoint prime pools $R_j$ and $L_{j,k}$, with divergent reciprocal sum in each pool (partition the remaining divergent prime harmonic series into countably many such pools). Take all zero residues on the centers $2d_j r$ for $r\in R_j$, and leaves $2p_{j,k}\ell$ for $\ell\in L_{j,k}$. Assign center–leaf edges in the same exact group to the leaf. At a center the only paid gcd labels are $2d_j$ and $2$; a leaf pays only $2p_{j,k}$ and $2$, so $D\le2$. Nevertheless every center in group $j$ has at least $j$ realized proper gcd labels $2p_{j,k}$. Even after deleting any family of finite reciprocal mass, every pool has retained members and those labels persist at retained centers. Thus uniformly bounded compatible gcd diversity is strictly stronger as a hypothesis, even modulo summable rule deletions. The board is sparse: finitely many groups give finitely many scaled prime pools, and the tail is supported on multiples of its named core primes with reciprocal sum tending to zero. This board also has thin cores, so the example is not a claim of separation from all earlier methods.

On the other side, take $k+1$ primes and the $k+1$ moduli obtained by omitting one prime from their product, with zero residues. The compatible graph is complete, and each incident pair label is distinct at its vertex. Summing all pair inequalities gives $D\ge k/2$; setting each mark to $1/2$ attains this. This shows that universal bounded-payments cannot follow just from distinct moduli and CRT compatibility. The actual exposure-priced vertex covers, not universal orientation, are the next candidate for the unrestricted conjecture.
