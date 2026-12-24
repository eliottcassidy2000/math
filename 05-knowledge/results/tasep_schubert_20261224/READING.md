# Reading Defant and Long together

## Scope and sources

**CITED.** The following is a proof map of the supplied versions. The new arguments are in the linked notes. No formal verification or priority claim is made here.

| Input | Version used | SHA-256 of the supplied PDF |
|---|---|---|
| Colin Defant, [Schubert Positivity for the Inhomogeneous TASEP on a Ring](https://arxiv.org/abs/2612.35056v1) | arXiv 2612.35056v1, 21 December 2026, 17 pages | `602a8e0ba6fa0794f64efdec835e95a5704042c2813c441dcd314e00ed56a0a1` |
| Christopher D. Long, [A graded counting rule and exact Schubert multiplicities for the inhomogeneous TASEP on a ring](https://hexagonmath.org/pdf/2612.06708v1) | Hexagon 2612.06708v1, 23 December 2026, 10 pages | `c6524cc60731c7ee71148bcd1caba07a9ee2f5d0a977c9134d766f6ff844b3c6` |

The identifiers come from two different archives. Defant describes a Lean formalization relative to literature inputs. This packet uses his mathematical statements as citations. It does not depend on that formalization, Lam's parity algorithm for ordinary multiplication, or the computational checks reported in either paper.

## The common object

Fix $n\ge3$ distinct labels on a ring. A clockwise adjacent ascent $i<j$ swaps at rate $x_i+u_{n+1-j}$. Rotation preserves the stationary weight, so take $w_1=1$. Defant fixes a common normalization by prescribing
$$
 \psi_{\mathrm{id}}=\prod_{i<j}(x_i+u_{n+1-j})^{j-i-1}.
$$
This fixes the overall degree $\binom n3$. There are three distinct operations that matter for questions about multiplicity.

1. Divide by $\eta_w$, the product of the forced jump rates. For each $s=1,\ldots,n-2$ look clockwise from $s+1$ to $s$. Each encountered $j>s+1$ contributes the factors with $1\le i\le s$. Defant calls the quotient $F_w$.
2. Specialize $u=0$. Only $\tau=\mathrm{id}$ survives in the expansion in $\mathfrak S_\sigma(x)\mathfrak S_\tau(u)$. At $u=0$ the divisor becomes a monomial. Setting $x=0$ instead corresponds at $q=1$ to reversing and complementing the state and exchanging alphabets (Defant Lemma 4.4).
3. Set Long's $q=1$ to recover the actual reduced weight. His $q$ counts powers in a trace. No stationarity for the graded family at general $q$ is used.

### A dictionary for the move data

Defant §3.1 takes the last letter and inserts it just after the initial $1,\ldots,r_j$. Long calls the length of the rotated suffix $H_j=n-r_j$. The nondecreasing list of heights uses $h$ at most $h-1$ times. Equivalently, the count of moves of type $s$ is $n-1-s-|C_s(w)|$ with the clockwise set just used to define $\eta$. This is a bijection. Hence height words, cyclic states and the multiplicities of rotation lengths can be interchanged without ambiguity.

| Quantity | Defant | Long or this packet |
|---|---|---|
| Number of later moves interacting with move $i$, before truncation | $b_i=n-1-r_i$ | $H_i-1$ |
| First later move missing its factor with $i$ | $i+b_i+1$ | $T_i=i+H_i$ |
| Omitted earlier slots in column $j$ | $\lambda_j=j-1-d_j$ | $\#\{i:T_i\le j\}$ |
| Active Vandermonde factors | $I_j=\{\lambda_j+1,\ldots,j-1\}$ | Full product with the first $\lambda_j$ factors cancelled at $q=1$ |
| Height of the $x$-column | $n-1-d_j$ | $c_j=n-j+\lambda_j$ |
| Fibre dimension | $b_j-d_j$ | $f_j=p_j-j$, $p_j=H_j+\lambda_j$ |
| Reduced degree | $\sum_j r_j$ | $\sum_j(c_j-f_j)$ |

Long's $p_j$ is a move slot. Defant's $p_c$ in (11) is indexed by a site in the spectral deformation. Defant's $v_h=u_{n+1-h}$ is a rate variable. Long's $v_i$ is a temporary independent letter. These distinctions matter when substituting one formula into the other.

## Defant, sections 2–5

**Exchange equations, pp. 4–9.** Inverting the spectral variables with $z_c=-1/t_c$ and dividing by their highest possible powers makes the undeformed coefficient the constant term in $t$. A suffix rotation is a cyclic shift followed by $r$ adjacent swaps of the moved letter past $1,\ldots,r$. The denominators of the exchange equations telescope against $\eta_{w'}/\eta_w$. The nontrivial step is Lemma 3.4. A string of divided differences converts a bounded-degree polynomial in the first site variable into an extraction at infinity with poles at the relevant $u$ letters. At each induction step a numerator cancels exactly one old pole.

In Proposition 3.3 an earlier move contributes a variable $\zeta_i$ to the new Vandermonde column precisely while its spectral prefix still has length less than $n$ before rotation. A saturated prefix no longer contributes. This explains why the truncation depends on $i$ and why the remaining indices form an interval. At zero spectral parameters Proposition 3.1 becomes
$$
 F_w=\left[\prod_j\zeta_j^{H_j-1}\right]_\infty
 \prod_j\frac{\prod_{i\in I_j}(\zeta_j-\zeta_i)
                  \prod_{p\le c_j}(x_p+\zeta_j)}
                 {\prod_{k\le H_j}(1-u_k/\zeta_j)}.
$$
At $u=0$ this is ordinary coefficient extraction. If a further rate divided this polynomial, its specialization would contribute a further variable to the known maximal monomial at $u=0$. This is where the earlier Kim–Williams monomial theorem enters the maximality claim.

**Why the geometry is positive, pp. 9–13.** The tower chooses $W_j/W_{j-1}$ as a line in $(E_{H_j}\oplus TW_{\lambda_j})/W_{j-1}$, with $T$ the shift on the truncated polynomial extension of $E$. Nested flags and injectivity on the earlier levels give rank $f_j+1$. In the inverse Chern polynomial, the shifted copy of $W_{\lambda_j}$ cancels the first $\lambda_j$ roots of $W_{j-1}$. The projective bundle formula therefore gives precisely the partial Vandermonde in each column (Lemma 4.2).

For the other factors form the sum of $U_{c_i}\otimes W_i$ through step $j$. The $c_i$ decrease weakly, so the new quotient is $U_{c_j}\otimes(W_j/W_{j-1})$. The dual of the sum is globally generated and its top Chern class is the entire product of the $x_p+\zeta_j$. Proper pushforward gives an effective class. A sufficiently large pair of flag varieties retains the monomials injectively in the required degree, so this implies positivity in the polynomial ring. For $\eta_w$ the multiplicity array decreases along both axes by reverse-complement symmetry. Each superlevel diagram contributes another effective class. Remark 4.5 interprets coefficients as intersection counts with multiplicities.

**Spectral and queue boundary, pp. 14–16.** Theorem 2.5 uses $u=0$ to trivialize the second flag. Each site factor becomes a Chern polynomial of a globally generated bundle. Formula (22) identifies the resulting coefficient of $t^\gamma$ with multiline queues with prescribed numbers of marked vacancies per column. The exponent does not specify the individual vacancy locations. In the stoned process a density-two stone forces one parameter to zero, so only part of this polynomial is physically read. Keeping both alphabets in the unstripped deformation can give negative coefficients already at $n=3$. In particular that positivity claim cannot supply a shortcut to the two-alphabet graded theorem.

## Long, sections 1–5

**Independent letters, pp. 2–4.** Factor out $\zeta_j^{d_j}$ and complete the Vandermonde. Give the missing denominator factors a weight $q$ and write $z$ for the move variables. Replace each occurrence of $qz_i$ in these denominators by the same independent letter $v_i$. The resulting nested sets of poles form prefixes of a single word $Y$ of $u$ and $v$ letters. Interpolation chooses unused poles in increasing move order. A chosen pole cancels in every later column by the full Vandermonde. Computing the interpolation backwards gives the divided differences $\partial_j,\ldots,\partial_{p_j-1}$ in decreasing $j$. On a Schubert index each such move kills it or removes a fixed string of descents, with no collisions among survivors.

**Closing the trace, pp. 4–6.** For $r=\lambda_m$ take a homogeneous degree-$b$ polynomial in $r$ letters, multiply the input by it in the first $r$ move slots, and project the independent output onto $v$-degree $b$. The trace in monomials sums matching input and output exponents. Multiplication by $q^b$ restores the desired substitution inside the constant term. Transfers only go to smaller indices. Long's recursive weights $d_j=1+d_{\lambda_j}$ at a return and zero otherwise bound the number of charged transfers. This $d_j$ is unrelated to Defant's active column size.

Switching to the homogeneous Schubert basis makes the trace a sum of products of two ordinary structure constants. The first multiplies the input by $\mathfrak S_\beta$. The second splits the surviving index on the interleaved alphabet, with the same $\beta$ required on the output. The dominant double Schubert splitting of the $x,z$ product gives exactly one candidate $\rho=\sigma C$ for each first index, subject to inversion containment. The optional odd-source-word rule counts the ordinary constants by ranks of binary placement matrices. It counts qualifying independent rows, not every separating subset. All the arguments here can use Long (4) without that algorithm.

**What Long settles, pp. 6–9.** A move increases the number of inverse descents exactly when it carries $n$. Before a second such move the trace has no extra alphabet, so the expansion is multiplicity-free. Once a second move occurs, Long constructs an index whose later columns peel by the last-variable leading coefficient. A remaining block of repeated letters supports an elementary Pieri chain. The transition steps and the Pieri steps can divide a forced sequence in exactly $t+1$ ways, yielding $1+q+\cdots+q^t$. This answers Defant's Conjecture 6.1. The same trace counts the weights with the forced factors restored and the spectral series with the outside $Q$ factors removed. Restoring those $Q$ factors is a different operation.

## The point of departure

Defant's $13524$ has a negative intermediate term in Example 2.4 that cancels under Monk's rule. Example 4.6 has a repeated coefficient at $(13452,13542)$. Long §3.1 separates the two objects by grade, but $\mathfrak S_{13542}(0)=0$. The surviving first indices are $164325$ and $25431$. Even the right multiplicity-free criterion for the two-alphabet problem therefore discards a necessary coordinate for Question 6.2.

The decisive operation is to **cut the trace before specializing the repeated letters**. If $\lambda_r=0$, the late rows use only simple generators strictly above those capable of reaching the early target. The two factors separate and degree is forced ([proof](TWO.md)). If $\lambda_r>0$, the extra return sees earlier letters at an additional cut. Nested cuts give distinct trace witnesses for one and the same coefficient ([proof](THREE.md)). This also explains why the six exceptional states at eight particles do not contradict single-grade support.

