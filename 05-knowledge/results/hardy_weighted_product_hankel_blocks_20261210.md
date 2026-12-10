# Summed prime-power product masks have exact character–Hankel blocks

**Exact spectrum and overlap.** Let \(R=\mathbb Z/p^n\), and let \(f:R\to\mathbb C\) be arbitrary. Form the single weighted mask \(M_f(x,y)=f(xy)\), summing targets before reading the matrix. Its singular values are the union of explicit Hankel blocks indexed by unit characters. Each block's rank is determined by its highest surviving valuation. Overlaps of row spaces admit a corresponding filtration formula. In particular, a *single binary union* with the minimum possible number of targets can be invertible on all of \(R\); its determinant is independent of the chosen target units.

This is about a sum of masks, not stacking outputs. It uses the same valuation shells as [the even-even Smith calculation](hardy_even_even_wedge_smith_20261210/README.md) and extends the Fourier organization of [one unit-group slice](odd_wedge_multi_target_group_algebra_20261210.md) across all valuations in characteristic zero. It makes no dynamical claim about Collatz.

## 1. Explicit blocks

Let \(G_m=(\mathbb Z/p^m)^\times\); for \(i<n\) write \(m_i=|G_{n-i}|\) for the number of residues of valuation \(i\), and put \(m_n=1\) for the zero layer. For \(0\le s<n\) write \(f_s(u)=f(p^s u)\) on \(G_{n-s}\), and set
\[
 \widehat f_s(\chi)=\sum_{u\in G_{n-s}} f_s(u)\overline{\chi(u)}
\]
when the character \(\chi\) of \(G_n\) factors through \(G_{n-s}\). Give a nontrivial \(\chi\) its least such precision \(c(\chi)\ge1\), the usual conductor exponent, and set \(a_s=\widehat f_s(1)/m_s\) for \(s<n\), \(a_s=f(0)\) for \(s\ge n\).

On shell \(i<n\), use the normalized function \(m_i^{-1/2}\chi\) evaluated on the unit part if \(\chi\) factors through \(G_{n-i}\). For the zero shell use its indicator in the trivial sector. These are orthonormal bases on the shells. The input sector \(\bar\chi\) maps to the output sector \(\chi\); indexing left and right bases accordingly, the nontrivial block is
\[
 H_\chi(i,j)=
 \begin{cases}
  p^{(i+j)/2}\widehat f_{i+j}(\chi),&i+j\le n-c(\chi),\\
  0,&i+j>n-c(\chi),
 \end{cases}\quad 0\le i,j\le n-c(\chi).
\]
The trivial block is \(H_1(i,j)=\sqrt{m_i m_j}\,a_{i+j}\), \(0\le i,j\le n\). Thus these are actual singular-value blocks, not only rank bounds.

For the proof, on row shell \(i\) and column shell \(j\) with \(s=i+j<n\), each unit column class modulo \(p^{n-s}\) has \(p^i\) lifts. The sum of a character over the lift subgroup is zero unless it factors to that precision. Otherwise substitute \(u=u_{\rm row}u_{\rm col}\), pulling out the output character. Normalization gives the factor \(p^i\sqrt{m_i/m_j}=p^{(i+j)/2}\). If \(s\ge n\) the arguments of \(f\) are zero, giving only the trivial block. The same algebra using unnormalized bases works for ranks over any field of characteristic not dividing \(p(p-1)\), after scalar extension to split its unit characters.

## 2. Rank, overlap, and an angle missed by ranks alone

For nontrivial \(\chi\), let \(s_\chi(f)\) be the largest \(s\le n-c(\chi)\) with \(\widehat f_s(\chi)\ne0\), or \(-1\) if none. Only the rows and columns numbered \(0,\ldots,s_\chi(f)\) are nonzero, and that square is invertible by its nonzero reverse diagonal. In the trivial block, put \(s_1(f)=\max\{s<n:a_s\ne f(0)\}\), again with empty maximum \(-1\). After removing the diagonal normalization, subtract the last row from all other rows and the last column from all other columns. This leaves a block for \(f(0)\) and the reverse-triangular block with entries \(a_{i+j}-f(0)\), supported on \(0,\ldots,s_1(f)\). Hence
\[
             \operatorname{rank} M_f
       =\mathbf 1_{f(0)\ne0}+\sum_{\chi}(s_\chi(f)+1).
\]

More precisely, the range in each nontrivial output sector consists of the character functions on the initial shells through \(s_\chi(f)\). In the trivial sector it consists of the initial shell indicators through \(s_1(f)\), together with the global constant when \(f(0)\ne0\) (the zero-indexed row of the original matrix supplies it). As \(M_f\) is symmetric this also describes its row space, treating rows as functions without conjugation. Therefore
\[
 \dim(\operatorname{row}M_f\cap\operatorname{row}M_g)=
 \mathbf 1_{f(0)g(0)\ne0}+\sum_\chi\bigl(1+\min(s_\chi(f),s_\chi(g))\bigr).
\]
For individual nonzero targets of valuations \(s,t\), this is \((\min(s,t)+1)\varphi(p^{n-\max(s,t)})\); with the zero target and a nonzero target of valuation \(s\), it is \(s+1\). For a single nonzero target the nonzero singular values are all \(p^{s/2}\), by the reverse-diagonal block formula.

The only possible principal angle strictly between \(0\) and \(\pi/2\) lies in the trivial sector. It occurs when exactly one mask, say \(f\), has \(f(0)\ne0\) and when \(s_1(g)>s_1(f)\). After removing the common initial shell indicators, the extra constant of \(f\) is the normalized indicator of the remaining tail. Its squared projection onto the extra shells of \(g\) is
\[
                         1-p^{-(s_1(g)-s_1(f))},
\]
the squared cosine of this angle. All other sector subspaces are coordinate prefixes, giving only zero or right angles.

## 3. A minimum-size invertible binary union

Over characteristic zero, a union of targets giving an invertible \(M_f\) needs \(f(0)=1\) because the zero row would otherwise vanish. For every conductor \(c\) admitting a nontrivial character, it also needs at least one target of valuation \(n-c\), or the corresponding block cannot have full rank. At odd \(p\) such characters exist at every \(c=1,\ldots,n\); at \(p=2\) they exist exactly at \(c=2,\ldots,n\). These are necessary bounds of \(n+1\) and \(n\) targets respectively.

They are attained by choosing zero and one arbitrary target at each required valuation. Every resulting highest nontrivial Fourier coefficient is a character value, so its block is full rank. The last nonzero shell has average \(1/(p-1)\) at odd \(p\), distinct from \(1\), and average zero at \(p=2\). Thus the trivial block also has full rank. If \(f\) is any such minimum union, the determinant magnitude is
\[
 \left|\det M_f\right|=p^{\,\sum_{k=1}^{n-1}(p^k-1)}
       \begin{cases}(p-2)^n,&p\ \text{odd},\\1,&p=2.\end{cases}
\]
Indeed a nontrivial conductor-\(c\) block has determinant magnitude \(p^{\binom{n-c+1}{2}}\). In the trivial block the reverse diagonal after subtracting the constant is \(a_{n-1}-1\), so its determinant magnitude is \(\prod_{i=0}^{n}m_i\,|a_{n-1}-1|^n\). Summing the \(p\)-exponents with the character counts \(|G_k|=\varphi(p^k)\) gives \(\sum_{k=1}^{n-1}(p^k-1)\).

This also identifies all Smith torsion away from \(p\). For each prime \(\ell\mid p-2\) at odd \(p\), the Fourier rank formula works upon reduction modulo \(\ell\), since \(\ell\nmid p(p-1)\). Every nontrivial block is still invertible. The last radial difference \(a_{n-1}-1\) vanishes, but the preceding one \(a_{n-2}-1\) is a unit when \(n\ge2\) (modulo \(\ell\), it is \(1/2-1\)); for \(n=1\) the radial rank drops by one directly. Thus exactly one Smith invariant is \(\ell\)-divisible, with valuation \(n\,v_\ell(p-2)\) by the determinant. This leaves the (p)-primary valuations themselves, but their number is accessible as follows.


## 4. How many \(p\)-primary Smith factors are nonunits?

For any of the minimum binary unions in section 3, its modular rank \(R_n\) over \(\mathbf F_p\) is
\[
 R_0=1,\quad R_1=p,\quad R_n=\varphi(p^n)+R_{n-2}\quad(n\ge2).
\]
Equivalently \(R_n=(p^{n+1}+1)/(p+1)\) for even \(n\) and \((p^{n+1}+p)/(p+1)\) for odd \(n\). The number of \(p\)-divisible Smith entries is \(p^n-R_n\).

First pivot on the zero residue, whose row and column are constant ones. The remaining matrix on nonzero residues is \(M_f-{\bf J}\), with \({\bf J}\) the all-ones matrix. For \(n\ge2\) its unit diagonal block is \(P-{\bf J}\) with \(P\) a permutation associated to the unique unit target. Since \(p\mid m_0\), its inverse modulo \(p\) is \(P^{-1}+{\bf J}\). For either positive-valuation shell, the indicator part of a cross-block row is either empty or a coset of unit lifts of cardinality \(p^i\) for some \(i>0\). Under the permutation \(P^{-1}\) its intersection with any other such class is empty or is again a coset with size a positive power of \(p\): the permutation is multiplication by the chosen target followed by inversion. The constant terms and all these intersections therefore give zero modulo \(p\). Thus eliminating the unit block has zero Schur correction on the nonunit subsystem modulo \(p\).

In that subsystem \(x=p x'\), \(y=p y'\), so entries depend only on \(x'y'\bmod p^{n-2}\); subtracting the constant has already removed the zero pivot. Every reduced residue has a nonzero representative on the original nonunit shells. Repetitions do not alter rank, and the resulting weighted pattern is exactly the minimum binary union at reduced depth with its zero pivot removed. This gives \(R_n=1+\varphi(p^n)+R_{n-2}-1\); at depth one the odd-prime unit block has determinant a unit modulo \(p\), and the binary zero-target matrix is invertible. This proof determines the number, not the sizes, of the \(p\)-primary factors.

The [exact modular replay](../../04-computation/experiments/hardy_weighted_product_hankel_blocks_20261210.js) checks 350 weighted masks, 343 overlaps, and 88,750 character actions at primes \(2,3,5\) by independent elimination and matrix multiplication in a splitting field. The [even-even depth shift](hardy_even_even_wedge_smith_20261210/README.md) points to ordinary product masks after both saturations; the [degree-eight norm-one closure](fermat_degree_eight_wild_support_complete_20261210.md) suggests governing each mode by its last nonzero diagonal; the [arc-flip Fourier profile](metagraph_arc_flip_gaussian_mixing_profile_20261210.md) suggests recording the surviving eigenspaces instead of only their total ranks.
