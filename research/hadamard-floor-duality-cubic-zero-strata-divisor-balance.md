# Cubic floor duality and the divisor-balance zero-product graph

Use the archive's [F=U+S classification and definitions](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/unifying_relations_20261028/README.md) and the [typed p²qr double-null comparison](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/aliquot_220_820_double_null_log_zeta_20261209.md). The three stated prime floor identities extend to all integers n≥2 with two exact, differently marked corrections.

Set M=(n−1)(n−2). Let A count the cubic floor sum, B the multiplication floor sum, and C the cube-root floor sum through M. Put Z=#{1≤k<n:n|k³} and Y=#{1≤i,j<n:n|ij}. Then
    A = (n−2)(n−1)(n+1)/4 + Z/2,
    B = (n−2)(n−1)²/4 + Y/2,
    C = (3n−5)(n−2)(n−1)/4 + Z/2.
For A pair residues of k³ and (n−k)³. A nonzero pair contributes n to their residue sum; a zero pair contributes 0. Thus A=(Σk³)/n−(n−1−Z)/2. For B do the same with i and n−i in each fixed column j. The unrounded totals are identical since Σk³=(Σk)²; their remainder ledgers need not agree. The floor inverse counts lattice points on the same staircase: for each 1≤t≤n−1, the number of k with t³≤kn is M−floor(t³/n)+1_{n|t³}. The last column contributes zero since (n−1)³=nM+n−1. Hence C=(n−1)M−A+Z. The inverse staircase and the direct cubic floor therefore have the same +Z/2 correction, and C−A is independent of the zeros. At a prime, even p=2, both corrections vanish. Exact integer replay n=2,…,85 checked all three formulas.

## A divisor-order graph, not just a shared numeral

An additive order d on Z/n has φ(d) residues. For two nonzero residues with additive orders d,e, their product is zero mod n exactly when de|n: read valuations prime by prime from gcd(i,n)=n/d. Thus Y is the sum of φ(d)φ(e) over directed incidences de|n, d,e>1. For a single residue the condition n|k³ is d³|n², so Z sums φ(d) over those strata. More generally for r nonzero coordinates the product-zero tensor entry is exactly d₁…d_r|n^(r−1). Reflection sees the nonzero residues in balanced pairs; the divisor-order graph sees exceptions to that pairing.

Recall F=U+S says the number F−S of *nonsquarefree* proper nontrivial divisors equals the number U of prime proper divisors; U is itself a subset of S. On the classified three branches, the cubic-zero strata (excluding order 1) and shape-only matching are:

- n=p: no proper divisor classes, no nonzero zero strata. Both defects vanish.
- n=p³: zero strata of the cube are p and p², of total weight p²−1. In the zero-product order graph the *prime* p and the *nonsquarefree* class p² are actual adjacent vertices, so the balance is realized by one zero-product matching edge. The multiplication defect is 2p³−3p²+1.
- n=p²qr with distinct primes: the only nonzero cubic-zero stratum is p, of weight p−1. There are three prime classes p,q,r and three nonsquarefree classes p²,p²q,p²r. The balance of their counts does *not* lift to a perfect zero-product matching. The class p is isolated across that bipartition, while q can match p²r and r can match p²q. The exact maximum is two. Thus the extra directions in the three-prime stencil really differ from the prime-cube direction. The Y correction can be read directly from the divisor incidences, or written n[(3−2/p)(2−1/q)(2−1/r)−2]+1 by summing the column zero counts gcd(i,n)−1.

This is the rigorous bridge: the old divisor ledger counts strata once, the floor ledger weights them by their residue populations, and the signed reflection forgets the labels but retains their total mass at zero. A count balance is not a matching, and a vanishing remainder imbalance is not reconstruction. These are arithmetic identities and marked graph comparisons, not a proof of Pollock or a Fermat-prime cutoff.
