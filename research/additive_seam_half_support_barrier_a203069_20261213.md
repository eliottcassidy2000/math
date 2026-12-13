# Bounded displacement versus bounded repair support

**Results.** The unrestricted 64-row seam interval is still 216–224 in this note. The new pruning rule is that **changing at most 32 row covectors of an eight-fiber pullback cannot improve on 224**, even allowing completely arbitrary changes on those rows. This holds about every pullback and every invisible gauge, not just a particular Boolean-degree model. Independently, the A203069 coverage argument works for any zero-density set of forbidden odd sums; for prime sums it gives a two-sided $O(n/\log n)$ displacement certificate without the sharp finite-state proof.

## A sparse forbidden-sum rule cannot strand a number

[OEIS A203069](https://oeis.org/A203069) starts at 1 and chooses the least unused positive integer of the opposite parity whose sum with the previous term is not prime. Every odd sum here is at least 3, so this is exactly the odd-composite rule. The same argument works with any set $S$ of forbidden odd sums, with $B$X$=|S\cap[1,X]|=o$X$$.

First choose a fixed integer $C\ge 16$ large enough that $B$X$\le X/16$ for $X\ge C$. Inductively the previous value is at most $2(n-1)+C$. Among candidates up to $2n+C$ there are at least $n+C/2-1$ of the required parity, at most $n/2$ already used, and at most $B(4n+2C)\le n/4+C/8$ blocked by their sum. This gives $a_n\le 2n+C$. Testing again with $X=n+2B(4n+2C)+4$ gives $a_n\le X$: if $X>2n+C$ the crude bound suffices, and otherwise the same blocked-sum bound applies.

If $m$ has not occurred through step $N$, consider the at least $\lfloor(N-1)/2\rfloor$ predecessors of the opposite parity with a known successor in that prefix. At each one either the distinct successor is less than $m$ or the sum with $m$ lies in $S$. The former can happen at most $\lfloor m/2\rfloor$ times and the latter at most $B(2N+C+m)$ times. Thus
$$
N-m\le 2B(2N+C+m)+3.
$$
Letting $N\to\infty$ with $m$ fixed proves coverage. Taking $N=2m$ first gives $a^{-1}$m$\le 2m$ for all sufficiently large $m$; applying the same inequality at $N=a^{-1}$m$-1$ gives the sharper lag. For primes use the elementary upper bound $\pi$X$=O(X/\log X)$. The forward and inverse upper bounds together give $a_n=n+O(n/\log n)$ and $a^{-1}$m$=m+O(m/\log m)$. In particular, selecting actual prime *values* from this permuted tape and selecting them in natural order differ by a cut-boundary window, not an equality of consecutive prime gaps.

The first five terms (1,8,7,2,13) already witness displacement 8 and jump 11. The argument above does not certify the global upper bounds 8 and 11 reported in the discussion. The separation between a coverage certificate and a bounded-state certificate is the analogy with the seam, not a transfer of prime arithmetic to the seam.

## Half-support barrier at 64 rows

Set $V=\mathbf F_2^6$. Write (L_x\in V^*) for the covector in row $x$, and let an edge $xy$ be bad if $(L_x+L_y)(x+y)=0$. Start with an eight-fiber pullback $L_x^0$, with bad comparisons precisely within the eight cosets of a fixed three-space $K$; its cost is $8\binom82=224$. For an arbitrary proposed assignment write $L_x=L_x^0+D_x$ and $t=|\{x:D_x\ne 0\}|$.

A single row edit toggles 32 edges, at most four of them originally bad (the restriction to $K$ is either zero or has weight four). Thus each single edit raises cost by at least 24. With many edits the only correction is on a pair toggled by both endpoints. Define the *reciprocal graph* on the edited addresses by putting an edge when both $D_x(x+y)$ and $D_y(x+y)$ are 1. In the sum of single-edit cost changes each such originally good edge contributes $+2$ in error and each originally bad edge contributes $-2$ in error. Consequently
$$
\operatorname{cost}(L)-224\ge 24t-2e(R).
$$
There is no restriction on the higher Boolean coefficients of (D).

### Bounding reciprocal edges

For a clique with representatives $x_1,\dots,x_s$, define affine functions $f_i$y$=1+D_{x_i}(y+x_i)$. Then $f$x_i$=e_i$, the coordinate unit vectors. The image of (f) is an affine space containing their affine span, the odd-weight hyperplane. Hence it is exactly this hyperplane (each fiber has size $2^{7-s}$) or the full space (each fiber has size $2^{6-s}$); the latter is possible only for $s\le6$. In particular $s\le7$. Any reciprocal edge from $y$ to $x_i$ requires $f_i$y$=0$.

Take a maximum clique, of size $s\ge5$, and remove it, leaving $m=t-s$. In the odd-image case at most $s(2^{7-s}-1)$ exterior vertices can account for weight-one vectors, since each such fiber contains its representative. All others have weight at least three. The number of cross edges is at most
$$
(s-3)m+2\min\{m,s(2^{7-s}-1)\}.
$$
In the full-image case, at most $2^{6-s}+s(2^{6-s}-1)$ exterior vertices map to weight zero or one. None sees all $s$ representatives because the clique is maximum. The cross-edge bound is therefore
$$
(s-2)m+\min\{m,2^{6-s}+s(2^{6-s}-1)\}.
$$
If the maximum clique is at most four, Turán gives (e(R)\le T_4(t)\), the edge count of a balanced complete four-partite graph. These tests also apply to every induced reciprocal graph.

The following integer replay evaluates the resulting recurrence $F(t)$, an upper bound on (e(R)). All 33 inequalities $2F(t)\le24t$ for $0\le t\le32$ hold. At $t=32$ the upper bounds in the four branches (no 5-clique, then maximum size 5, 6, 7) are ($384,374,378,362$): equality at that radius would require the reciprocal graph to be a complete balanced four-partite graph and all single-edit and double-toggle bounds to be tight.

```js
function turan4(t) {
  const q = Math.floor(t/4), r = t%4;
  return (t*t-r*(q+1)**2-(4-r)*q*q)/2;
}
const F = [0];
for (let t=1; t<=32; ++t) {
  const bounds = [turan4(t)];
  for (let s=5; s<=Math.min(7,t); ++s) {
    const m=t-s;
    const odd=(s-3)*m+2*Math.min(m,s*(2**(7-s)-1));
    const full=s===7 ? 0 :
      (s-2)*m+Math.min(m,2**(6-s)+s*(2**(6-s)-1));
    bounds.push(s*(s-1)/2+Math.max(odd,full)+F[m]);
  }
  F[t]=Math.max(...bounds);
  if (2*F[t]>24*t) throw Error(String(t));
  if (t===32 && bounds.join()!=="384,374,378,362") throw Error(bounds);
}
```

An invisible gauge is any increment leaving every original pair test unchanged. Its addition to a reference pullback does not alter that reference's bad graph, so the same proof works around it. Thus a hypothetical 216–222 board must differ on **at least 33 rows from every gauge of every pullback**. This is a search-space obstruction, not an unconditional increase from 216. The adjacent [hyperplane bound](https://github.com/eliottcassidy2000/math/blob/cb03167a720000afbd8204cd76759b7b28aa6fe2/research/additive_seam_rigid_hyperplane_cross_cost.md#combining-the-code-with-the-52-error-gap-gives-216) excludes boards having an internally optimal 32-row affine half, whereas the present condition permits arbitrary sets of unmodified rows and refers to row covectors, not just internal errors.
