# Full multiplier wheels have maximal minimal-cover arity asymptotic to half

Generalize the [width-eight route bound](https://github.com/eliottcassidy2000/math/blob/5b93f0e1d683c408f08c6487088613a1d72bb878/research/gilbreath-width8-private-holes-mixed-multiplier-deficit.md). Let \(p>b\ge3\) be prime, put \(N=p-1\), and prescribe any fixed prefix residues including the seam \(0\). Each alternative mark \(a\) supplies the full block \(\{a,2a,\ldots,ba\}\). An inclusion-minimal family filling the wheel has size \(r\). Put \(m=\lfloor b/2\rfloor\), \(C=(m-1)(m+\lceil m/2\rceil)\). Then
\[
r\le \left\lfloor\frac{(b+C)N}{2b-1+2C}\right\rfloor.
\]
In particular \(r/N\le1/2+O(b^{-2})\) uniformly in \(p\). This replaces the degree bound's \(O(b^{-1})\) excess. It does not supersede the individually optimized width-eight bank.

## Pack all the rows at one transport ratio

As in width eight, choose one private residue per mark. Let \(S,P\) be the banks of selected marks and chosen residues. Each has \(r\) elements and their induced incidence is a matching. Consequently the exact number of edges from \(S^c\) to \(P^c\) is \(bN-(2b-1)r\). For every \(j\in[1,b]\) the set \(D_j=jS\cap P\) has size at least \(2r-N\).

For a target multiplier \(k\), choose a transport ratio \(d\ne1\) and write \(i=dj,\ t=k/d\), where all of \(i,j,t\) are integers in \(1,\ldots,b\), and \(t\ne j\). Each \(h\in D_j\) maps to a genuinely leftover edge \((h/i,(t/j)h)\) of multiplier \(k\). For fixed \(d,k\), the routes for different \(j\) are disjoint: their first coordinates are \(a/d\) for their private owners \(a=h/j\), and there is exactly one chosen private hole per owner.

* At each of the \(m\) even \(k\le b\), use \(d=2\). There are \(m-1\) eligible \(j\)'s, all \(1\le j\le m\) except \(j=k/2\).
* At each of the \(\lceil m/2\rceil\) odd \(k\le m\), use \(d=1/2\). There are \(m-1\) eligible \(j\)'s, the even \(j\le b\) except \(j=2k\).

Different \(k\) mean different physical edges. Thus \(bN-(2b-1)r\ge C(2r-N)\). The proof uses multiplying and halving only as a *common transport* of owners, not as a claim about Collatz stopping.

## A half-density obstruction, with no loss in the abstract wheel

Fix \(b\ge3\). Choose a prime \(q\in(b/2,b]\), and choose \(p>b\) with \(p\equiv1\bmod 8\) such that precisely \(q\) among the odd primes through \(b\) is a quadratic nonresidue. For \(b=3\) choose \(q=3\); in general Bertrand's postulate supplies an odd \(q\). Quadratic reciprocity and CRT specify a compatible reduced class, and Dirichlet gives infinitely many such \(p\). Exactly one integer in \(1,\ldots,b\) is now a nonresidue: \(q\) itself, since \(2q>b\).

With prefix \(\{0\}\), use all nonzero square marks \(a\). Every nonsquare \(qa\) has exactly one owner, while the squares are covered by multiplier 1. Thus \(r=N/2\) exactly. More generally, remove the square marks whose private nonsquares already lie in a prescribed prefix. If that prefix contains fewer than \(b-1\) nonsquares, each nonzero square still has at least one of its \(b-1\) suppliers. This gives a peak arity between \(N/2-O(b)\) and \(N/2+O(N/b^2)\) when the geometric stem has that small contamination.

The archived [quadratic width-eight stem](https://github.com/eliottcassidy2000/math/blob/b163d3cf4367fafbef31d726fddb3ebcb70063f9/research/gilbreath-quadratic-wheel-private-hole-large-obstruction.md) is an actual synthetic marked-stem example of the contamination criterion. The abstract width bound does not presume that every residue-level stem has a strict first-hit realization. No claim about consecutive primes follows.

Archive hooks: [paired transport of Fibonacci marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/fibonacci-walsh-bank-under-a-stopping-gate.md) motivates holding the ratio fixed while the index changes; [Latin carry ownership](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/latin-carry-owner-uncertainty-and-distinct-read-packing.md) makes the disjointness an owner test; [Kakeya phase covers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rational-frobenius-kakeya-real-norm-gap.md) separate coverage from a common geometric realization.
