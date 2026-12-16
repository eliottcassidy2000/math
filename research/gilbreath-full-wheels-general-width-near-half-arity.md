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

## Realization on a strict common synthetic stem at every dyadic width \(b\ge8\)

Take the [two-local-first-hit chart](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md) with letters \(1,5,t\), alternating/full/full masks, and \(C=2p,K=p+1\). Choose \(q>5\) in \((b/2,b]\) (take 7 for \(b=8\), use Bertrand for \(b\ge16\)); keep the residue character conditions of the previous section and impose \(p\equiv1\bmod3\), compatible since 3 must be a square. Then \(C,K\) are even, \(C\equiv K\not\equiv0\bmod3\), and \(C<3K\) gives the strict first hit. Choose \(p>6b\) in its residue progression.

Relative to the fixed right seam, prefix offsets modulo \(p\) form the union
\[
[-5b-b/2,-5b]\quad\text{and}\quad\{-5b,-5(b-1),\ldots,-5,0\}.
\]
Indeed the first block has alternate steps 1 and 0 modulo \(p\), and the second advances by 5. The second set has precisely one nonsquare, \(-5q\), since \(-1\) and 5 are squares; the first contributes at most \(b/2+1\) nonsquares. The total is at most \(b/2+2<b-1\). Keep all square marks except the owners of these already-covered nonsquares. For each surviving mark \(a\), choose \(t\equiv a\bmod p,\ t\equiv2\bmod3\), large enough that the full third block gap is more than twice the common middle gap. This gives the strict second hit and a full block with residue stencil \(a[1,b]\).

Consequently the full family obstructs at \(p\), while every deletion passes at \(p\). A common dilation by the product of primes at most the total number of addresses, excluding 3 and \(p\), makes all other relevant non-3 wheels stationary. The mod-3 gate still misses a residue with all the full third masks, because their letters are all 2 modulo 3 and both constants remain congruent units. The same dilation preserves both strict inequalities and works for every proper subfamily. Thus there are strict synthetic obstructions with at least \((p-1)/2-b/2-2\) indispensable arms for arbitrarily large \(p\) at each such width. This realizes the residue-level construction with a physical shared stem, still not with consecutive primes.

## One physical stem per dyadic width, with no prime-dependent rescaling

The preceding lift can be sharpened: fix \(b\ge8\) dyadic and an odd prime \(b/2<q\le b\) with \(q>5\). Put \(F=q\prod_{\ell\le b+1}\ell\) (over primes). Choose \(K\) of the form \(2^s\) or \(5\cdot2^s\) strictly between \(F/8\) and \(F/5\), and put \(C=F-5K\). Such a \(K\) exists: consecutive values on the two ladders have ratios \(5/4\) and \(8/5\), and equality of the open interval with a gap of the latter kind would force \(F=40\cdot2^s\), impossible as \(3\mid F\). Here \(K\) is even and a unit mod 3, \(C\equiv K\bmod3\), and \({\rm rad}(K)\mid C\) because every prime of \(K\) divides \(F\). Dilate this stem *once*, by the square of the product of primes through \(2b+1\) other than 3. Write \(C',K',F'\) for the fixed physical parameters. The strict first hit is unchanged, and the prefix misses a residue on every wheel: low primes other than 3 see all zero, the 3-wheel sees the known alternating/full gate, and higher primes see at most \(2b+1\) addresses.

For the obstruction primes choose \(p>2b+1\) with \(-1\) a square, \(q\) a nonsquare, and every other prime dividing either a nonzero fixed prefix offset or an integer \(1,\ldots,b\) a square. Impose \(p\equiv1\bmod3\). These requirements are a finite compatible CRT condition on quadratic characters. Thus only \(q\) is nonsquare within the full multiplier block, and the character of a fixed nonzero prefix offset is dictated by its \(q\)-valuation parity.

In the middle segment the offsets are \(-iF'\), \(0\le i\le b\). The exponent \(v_q(F')\) is even, so the sole nonsquare is at \(i=q\). The remaining segment has offsets
\[
-bF'-rF'+K' L_r,\qquad
L_{2s}=9s,\quad L_{2s+1}=9s+5,\quad 0\le r\le b.
\]
The ratio \(F'/K'\), viewed \(q\)-adically, has valuation 2; the exponent \(v_q(K')\) is even. Thus an odd \(q\)-valuation requires \(q\mid L_r\). On each of the two progressions this can occur at most once, because \(q>5\) and \(b/2<q\). For sufficiently large obstruction primes there are therefore **at most three** nonzero nonsquares in the fixed prefix, with no scaling depending on \(p\).

Delete their owners from the square-mark bank, so at least \((p-1)/2-3\) arms remain. For each mark \(a\), choose its letter \(t\) by CRT: modulo \(p\) impose \(C'+K't\equiv a\); modulo 3 impose \(t\equiv2\); at every other prime through the total address count impose \(C'+K't\equiv0\). If such a prime divides \(K'\) this last condition is automatic by \({\rm rad}(K')\mid C'\); otherwise it determines a residue. Increase the letter in its progression to make the second local hit strict. All these additions are stationary at other relevant wheels, while every proper subfamily has a private hole at \(p\). Hence one fixed physical stem, at each dyadic width, realizes near-half minimal obstructions for infinitely many primes. The primes again index *synthetic admissibility*, not a sequence of consecutive-prime gaps.
