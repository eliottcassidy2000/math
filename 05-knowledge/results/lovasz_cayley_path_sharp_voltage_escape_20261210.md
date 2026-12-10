# Sharp voltage escape for two-generator abelian Cayley paths

Let $G=\langle u,v\rangle$ be a finite abelian group, with $u,v$ distinct nonzero generators of this generating set. Put $w=v-u$, $m=\operatorname{ord}(w)$, $n=[G:\langle w\rangle]$, and $nu=tw$ with $t\bmod m$. Give every $u$-arc the same voltage $U$ and every $v$-arc the same voltage $V$ in a finite abelian voltage quotient $A$ (already quotient by the subgroup one wants to escape). Call a Hamilton path escaping when its sum of arc voltages is nonzero in $A$.

**Theorem.** If $U\ne V$ in $A$ and $n\ge3$, an escaping Hamilton path starts at every prescribed vertex and needs at most **$2m$ arcs of type $v$**. The bound is sharp for every $m\ge2$, even with a connected Cayley lift. If $n=2$, an escaping path fails to exist exactly in the explicitly classified exceptional case below. This is a constant-generator-voltage result and makes no claim for heterogeneous marks or the general [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

## 1. An arithmetic invariant of the terminal cut

By the [terminal-coset normal form](https://github.com/eliottcassidy2000/math/commit/e75ff7321cc294007aa7bfc61862daf28eaa6892), for a fixed start a path using the second generator on $k$ whole difference cosets and on $\ell$ arcs of the one exceptional coset has
$$
K=mk+\ell,\quad 0\le k\le n-1,\quad 0\le \ell\le m-1.
$$
For any choice of the $k$ whole cosets, it is Hamilton exactly when $T_r C_{\ell+1}$ is one cycle on $\mathbb Z/m$, with $r=t+k$, $T_r$ translation by $r$, and $C_{\ell+1}=(0\ 1\ \cdots\ \ell)$. To recall the reduction: the partial successor minus $u$ takes each position to itself or its next position in its $w$-coset; the one missing domain and one missing image force the exceptional interval, while every other coset is constant. Contract one lap of the quotient cycle. Closing the exceptional interval gives the displayed permutation, and opening the added arc at its terminal point gives the required path. Translation gives the same choices from every start.

Write $S_m(r)$ for the set of good $\ell$. Its endpoints are
$$
\min S_m(r)=\gcd(m,r)-1,\qquad \max S_m(r)=m-\gcd(m,r+1).
$$
The minimum joins the rotation cycles by touching one point of each; the maximum follows by swapping the two step types and reflecting the cut. Define the *span divisor* as the gcd of differences of good cuts, with value zero for a singleton. Then
$$
\gcd(S_m(r)-S_m(r))=
\begin{cases}
0,&r=0,-1,\\
m-1,&m\text{ odd},\ r=(m-1)/2,\\
2,&\text{otherwise}.
\end{cases}
$$
In the first case the sets are respectively $\{m-1\},\{0\}$; in the central case they are $\{0,m-1\}$, since the two steps are opposite units and a Hamilton path on their bidirected cycle cannot reverse direction.

For the last case use the [Curran–Witte primitive-ray profile, in Park's consecutive-step formulation](https://arxiv.org/html/2610.03763v1#S3.SS2). Reflecting $x\mapsto\ell-x$ turns our forward prefix cycle into Park's backward cut; exchanging the generator coordinates yields the lattice
$$
\Lambda_r=\{(x,y):rx+(r+1)y=0\bmod m\}.
$$
The consecutive good-cut gaps are twice the heights $\lfloor(m-1)/(x+y)\rfloor$ of its internal primitive rays with $x,y>0$ and length $x+y\le m-1$. In particular, all gaps are even. If there are at least two internal rays and all heights were at least two, adding two consecutive primitive vectors would create a ray strictly between them of length at most $m-1$, a contradiction. If there is only one internal ray of height at least two, neither boundary gcd can exceed one: a boundary primitive vector then has length at most $\lfloor(m+1)/2\rfloor$ and adding it to the internal vector creates a second internal ray of length at most $m-1$ (for boundary gcd two, $m$ is even and the internal length is at most $(m-2)/2$). With both boundary gcds one, the endpoint formula says the single gap is $m-1$, so the ray has height $(m-1)/2$ and length exactly two. Thus it is $(1,1)$, forcing the central case. There are no internal rays only when the cut endpoints coincide, or $\gcd(m,r)+\gcd(m,r+1)=m+1$. The two divisors are coprime with product at most $m$; the equality forces one to be one and the other $m$. All remaining cases therefore have a gap of exactly two.

The primitive-ray statement is prior work; the span-divisor corollary is the feature used here to distinguish voltages.

## 2. The sharp escape bound and exceptions

Let $\delta=V-U$ have order $d>1$. The path voltage is $(mn-1)U+K\delta$. If $-(mn-1)U$ does not lie in $\langle\delta\rangle$, every path escapes. Otherwise all nonescaping counts occupy one residue class modulo $d$.

For even $d$ and $n\ge2$, compare the largest count at $k=0$ with the smallest at $k=1$. Their difference is $2\gcd(m,t+1)-1$, odd, so they cannot both fail. Both are below $2m$.

For odd $d>1$, a whole terminal cut set can fail only if its span divisor is a multiple of $d$. Thus it must be one of the singleton returns $r=-1,0$, or the central return when $d\mid m-1$. The eligible central return is not adjacent to either singleton return (when $m=3$ its difference is two and no odd $d>1$ divides it). If every cut for both $k=0$ and $k=1$ fails, the consecutive returns must therefore be $t=-1$, $t+1=0$. For $m=2$, the reverse ordering is also consecutive but has boundary count difference one and cannot fail. In the failing ordering the two unique counts are $0$ and $2m-1$. This forces $(mn-1)U=0$ and $d\mid2m-1$. If $k=2$ is available, take the smallest cut at return $1$, namely $\ell=0$. Its count $2m$ escapes because $2m$ and $2m-1$ differ by one.

This proves the theorem and gives the complete small-quotient obstruction:
* $n=2$, $U\ne V$: no escape precisely when $t=-1$, $(2m-1)U=0$, and $d\mid2m-1$.
* $n=1$, $U\ne V$: no escape precisely when $(m-1)U+(\gcd(m,t)-1)\delta=0$ and $d$ divides the span divisor of $S_m(t)$ above (every $d$ divides zero).
* If $U=V$, all Hamilton paths simply have voltage $(mn-1)U$.

**Sharpness.** For any $m\ge2$ and $n\ge3$ use $G=\mathbb Z/(mn)$, $u=-1$, $v=n-1$, $w=n$, and voltage marks $U=0,V=1$ in $\mathbb Z/(2m-1)$. The lift is connected: the unmarked $-1$ step generates the base and the marked step supplies deck generator 1 after cancelling its base component. Here $t=-1$. The only counts below $2m$ are the two failing possibilities $0,2m-1$, and a path at count $2m$ escapes. With the same construction and $n=2$, the lift is connected but the two monotone Hamilton paths both have voltage zero, so connectivity of the lift alone does not imply escape.

## Replay and crossovers

Directly iterate the prefix permutation from its formal cut point for all $2\le m\le65$, all $r$ and cuts. All 2,144 spectra match the span-divisor classification. Build the corresponding total-count sets for $1\le n\le7$, all $t$, and $2\le d\le2m+3$; choose the unique potentially failing baseline at the minimum count, and find the first count different modulo $d$. Across 1,341,312 checks the $n=2$ classification and the $n\ge3$ bound match, and all sharp examples attain $2m$.

* [The marked composite switch bound](https://github.com/eliottcassidy2000/math/blob/21ffff468e0675eeabe1565e0bddbea4164d8c15/05-knowledge/results/lovasz_commuting_switch_character_rank_20261210.md) treated cycles by avoiding several prime residues at once. Here exact path coset cuts replace unit return and reduce the obstruction to a single count residue.
* [The endpoint-tolerant orbit crossing audit](https://github.com/eliottcassidy2000/math/commit/dbd62b38f10246a227cc05017c972c41d3a1f4e6) motivated distinguishing the start and the forced terminal interval, rather than assuming that deleting an arbitrary cycle arc gives the sharp voltage certificate.
* [The paired arithmetic precision discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796935559300049) suggested asking what one exact quotient can read from the full cut spectrum, rather than using only the outer endpoints.
