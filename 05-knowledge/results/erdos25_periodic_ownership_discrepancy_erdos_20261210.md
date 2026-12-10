# Erdős #25: periodic ownership and one-sided discrepancy

**PROVED, sufficient criterion.** Uniform all-phase harmonic convergence follows from a summable mass budget for periodic covers of the first-owner sets and a sublogarithmic sum of their activation-aware discrepancy costs. The blocks can interleave and each periodic cover can use a different period. **OPEN:** Constructing these covers and sublogarithmic charges for arbitrary singleton families.

## 1. One periodic bill

For a periodic set $V\subset\widehat{\mathbb Z}$ (a union of residue classes modulo $Q$), let $\beta=\mu(V)$ and write
$$
D_+(V)=\max_{\substack{x\bmod Q\\0\le t\le Q}}
\left(\sum_{u=1}^{t}\mathbf 1_V(x+u)-\beta t\right).
$$
This is one-sided, and periods of length $Q$ add zero discrepancy, so it bounds the same expression for every nonnegative integer $t$. Equivalently it is the range of the cumulative centered counts on one period: a forward cyclic interval connects a minimizing prefix to a maximizing prefix. In particular $D_+(V)\le\beta Q$. Also if $1_V=\sum_i c_i1_{a_i\bmod q_i}$ is any finite signed expansion, then $D_+(V)\le\sum_i |c_i|$, since the discrepancy of each congruence class on any interval has absolute value at most one. This allows lower-period certificates without using their full common LCM as a charge.

For every phase $x$ and $X\ge M\ge1$,
$$
\sum_{n=M}^{X}\frac{\mathbf 1_V(x+n)}n
\le \beta\sum_{n=M}^{X}\frac1n
+2\log\!\left(1+\frac{D_+(V)}M\right).
$$
Indeed the partial sums of $1_V-\beta$, starting at $M$, are upper bounded by $\min(t,D_+(V))$. Discrete summation by parts against decreasing positive weights then bounds the signed weighted sum by the positive increments of this cap: weights $1/M,1/(M+1),\dots$ for its first $\lfloor D_+\rfloor$ units and the appropriate fractional last unit. Their sum is at most $\int_0^{D_+}2\,ds/(M+s)$, since $M+\lfloor s\rfloor\ge(M+s)/2$.

**Check on order of magnitude.** If $V$ has $L$ consecutive residues in a period of length $Q\ge 2(M+L)$, a phase can put all of them at $M,\ldots,M+L-1$. At $X=M+L-1$ the excess is exactly $(1-L/Q)\sum_{n=M}^{M+L-1}1/n$, of order $\log(1+L/M)$, with $D_+(V)=L(1-L/Q)$. Hence a uniform bound of smaller order cannot use only the abstract periodic parameters $M,\beta,Q$. This is an abstract periodic test, not a claim of a counterexample built from singleton rules.

## 2. Ownership after erasing earlier blocks

In the [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) convention let $C_i=a_i+m_i\widehat{\mathbb Z}$ and activate rule $i$ starting at $n=m_i$. Partition the rules into nonempty finite blocks, sorted by increasing minimum modulus $M_j$; block ranges need not be disjoint. Let $U_j$ be the ambient block union and
$$
E_j=U_j\setminus\bigcup_{k<j}U_k .
$$
For each $j$ choose any periodic cover $V_j\supseteq E_j$, of mass $\beta_j$ and one-sided discrepancy $D_j=D_+(V_j)$. For example, use $E_j$ itself, or $U_j\setminus B_j$ where $B_j$ is a periodic subset of the earlier ambient union; a submask can save the full-prefix conductor. Suppose
$$
\sum_j\beta_j<\infty,\qquad
\sum_{j:M_j\le X}\log(1+D_j/M_j)=o(\log X).
$$
Then the activated harmonic averages converge uniformly over all additive phases to $\mu(\bigcup_j U_j)$. This in particular settles the given family at phase zero.

For the upper estimate at time $n$, an activated witness in block $k$ has $M_k\le n$. The point $x+n$ belongs to exactly one first-owner set $E_j$ with $j\le k$, so $M_j\le n$; it need not have an active witness in its owner block. It is nonetheless safe to count it using $1_{n\ge M_j}1_{V_j}(x+n)$. For a fixed $J$, points with $j\le J$ are counted using just $\bigcup_{j\le J} U_j$, a fixed periodic union. For the tail use the previous weighted bound; the normalized excess is at most $\sum_{j>J}\beta_j+o(1)$, uniformly in phase. These tail masses tend to zero. The lower estimate comes from the actual first $J$ blocks once all their rules are activated, followed by $J\to\infty$. For the exact $E_j$, the mass condition is automatic; controlling the discrepancy is the remaining cost.

## 3. A calibration outside reciprocal summability and the null-boundary criterion

Here is a primitive squarefree family of unbounded squarefree rank for which the criterion applies uniformly across independently chosen fine residues. Its reciprocal sum diverges and its ambient union is dense with Haar mass at most $1/8$. In particular its additive profinite boundary has positive Haar mass.

At stage $s\ge1$ take a finite bank of fresh primes, all above every prime previously used, with product $D_s$. Take it large enough that
$$
\sum_{\substack{d\mid D_s\\\omega(d)=s}}1/d\ge 2^{s+4}.
$$
This is possible: the ordered distinct $s$-tuples have reciprocal mass at least $(\sum_{p\mid D_s}1/p-s)_+^s$, and divide by $s!$. Independently choose a finite bank of new primes $a>A_s>D_s$ with reciprocal sum in $[2^{-s-4},2^{-s-3}]$; choose $A_s$ so large that no one prime can overshoot the interval when accumulating reciprocal mass. The divergence of the prime reciprocal sum makes both choices possible. For each such $a$, make one block of moduli $ad$ with $\omega(d)=s$. Give them any residues that all restrict to one chosen residue modulo $a$, but allow arbitrary residues on $d$.

The block has mass at most $1/a$; its actual union has period $aD_s$, $D_+\le D_s$, and $M\ge a$, so its charge is at most $D_s/a$. One can instead use the even cheaper cover by the single residue modulo $a$; we retain the bound for the **actual** block to illustrate the period-count bill. The stage charge is at most $D_s\,2^{-s-3}$, known before choosing $A_s$. Increase $A_s$, if necessary, so that the total of these bounds through stage $s$ is $\le 2^{-s}\log A_s$, and separate successive stages in modulus. At any cutoff where the latest started stage is $s$, the accumulated bill divided by $\log X$ is at most $2^{-s}$. Its mass sum is at most $1/8$, yet every stage contributes at least 1 to the original reciprocal sum. Within each block no two distinct moduli divide one another (same number of prime factors), different multipliers are not used as core primes, and stages have disjoint prime sets. The ambient union meets every profinite cylinder since a sufficiently late modulus is coprime to its period. Being open and dense with small mass, it has a large boundary. This example does not claim to evade other coarse-cylinder covering arguments.

**Next target:** find low-discrepancy signed expansions or submasks for crossing owner sets where unmasked block mass cannot be used. A counterexample to a proposed bound should keep $M_j$, the actual activation clock, distinct from the periodic conductor.
