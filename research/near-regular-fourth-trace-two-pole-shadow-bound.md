# Two-pole shadow inequality: the even near-regular fourth-trace gap is at least 12n asymptotically

Improves the [golden-ratio signed shore bound](https://github.com/eliottcassidy2000/math/commit/dc6ebf3e6d286ddf758374fba32e9926685dcb3f) and [Parmenides's heavy-degree cap](https://github.com/eliottcassidy2000/each-problem/commit/cc7db8134b39a80ae4f2d103a04e4f5aad001cc4) by retaining an actual row of the skew adjacency, not just one score cap at a time.

**Theorem.** For n=4k and near-regular S,
  tr(S⁴) ≥ n³+n+12n−O(n^(3/4)).
No matching upper bound or claim about Hamilton counts.

## Exact two-pole shadow
Keep the previous notation s=S1, w_ij=−C_ij on the same shore and D_ij across, t_i the signed degree of w. Then
 (S²)_ij = 1−s_i s_j−4w_ij (i≠j),
 (Ss)_i=1−4t_i,
 Σ t_i²=2k²−c,  Σ w=k,  Σ w²=U+k+c,
 1−k≤t_i≤k,  N≤U, |c|≤U,
where U=(tr(S⁴)−n³−n)/32 and N is total negative weight magnitude.

Regard row i of S as a perturbed copy of the fixed pole −s, with its diagonal corrected:
   S_(i,*)=−s^T+s_i e_i^T+η_i^T.
Precisely e_i'=2(k−t_i) nonzero coordinates of η_i, each ±2: the scalar product of row i against s is −(n−1)+2e_i'=1−4t_i. Multiplying the row by column j of S and using skew symmetry gives
  (S²)_ij=(Ss)_j+s_i S_ij+η_i^T S_(*,j)
          =1−4t_j−s_i s_j+s_i η_ij+η_i^T S_(*,j).
If η_ij≠0, the corresponding term in η_i^T S_(*,j) vanishes because S_jj=0. Thus the combined last two terms have magnitude ≤2e_i'. Comparing with the baseline expression proves the exact named inequality
  **|t_j−w_ij| ≤ k−t_i  (i≠j).**
In particular t_i+|t_j|≤k+|w_ij|. At t_i=k the entire signed degree ledger of every other vertex is literally row i of the defect graph. Large positive degrees cannot coexist arbitrarily: closeness to the pole forces all other signed degrees small unless some weighted entry pays for their discrepancy.

## Heavy-site charging
If U>2k the theorem is immediate, so U=O(k), N≤U. As in the prior heavy-degree proof, split vertices at |t|=k^(3/4); include a vertex v attaining the largest positive signed degree x, even if below threshold. The total absolute degree mass is O(k), so there are O(k^(1/4)) heavy sites. Their internal edges count O(k^(1/2)); by Cauchy–Schwarz and Σw²=O(k), their total absolute weight is O(k^(3/4)). Consequently on these heavy sites,
  Σ positive t_i ≤ k+N+O(k^(3/4)),
  Σ negative |t_i| ≤ N+O(k^(3/4)).
The squares of all light sites total O(k^(7/4)). Each individual |w_ij|≤1+sqrt(U)=O(sqrt(k)).

Set a=x/k∈[0,1], q=N/k=O(1). By the two-pole inequality, every positive heavy degree other than x is at most min(a,1−a)k+O(sqrt(k)), and every negative magnitude at most (1−a)k+O(sqrt(k)). Thus
  Σt²/k² ≤ a²+min(a,1−a)(1+q−a)+(1−a)q+O(k^(-1/4)).
If a≤1/2 the principal expression is a+q≤1/2+q. If a≥1/2 it is 2a²−2a+1+2q(1−a), convex in a, hence at most max(1/2+q,1). But the exact ledger Σt²=2k²−c makes its normalized value 2+O(1/k). This forces q≥3/2−O(k^(-1/4)). Since U≥N,
  tr(S⁴)−n³−n =32U ≥48k−O(k^(3/4))=12n−O(n^(3/4)).

The exact two-pole inequality, and not the asymptotic heavy split, is a finite named restriction usable in any further small-rung classification.

## Prospective equality structure
If U/k→3/2, the relaxed estimates force q→3/2 and a→1/2; the leading signed degrees must concentrate on five positive poles of height k/2 and three negative poles of magnitude k/2, up to o(k) residual heavy mass. Furthermore N/U→1 implies C positive unit weights carry all but o(k) of the defect energy, hence the negative mass lies on same-shore edges split equally between the two shores. The three negative poles of magnitude k/2 cannot be divided into two equal banks of total 3k/4. This suggests an additional strict gap: one must include the literal per-shore negative mass in the limiting optimization. It is not yet included in the theorem above.

## Archive connection
The old [signature simplex theorem](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md) identifies geometric pole alignment through the squared signed matrix. The present exact calculation makes a near-extreme signed score pole simultaneously constrain all other poles. Compare the [marked rotation and missing-lattice reconstruction](https://github.com/eliottcassidy2000/math/commit/190f82fd82867a9781790a158912127f5a7eb3f1): one named row imposes a shared coordinate restriction that a separate trace moment cannot supply.
