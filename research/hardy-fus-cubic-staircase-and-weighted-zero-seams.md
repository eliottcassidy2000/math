# One square for three floor sums: F=U+S on the exact-hit seams

Scope: exact identities for synthetic integer multiplication and power tables, not a claim about finding prime factors. Source: [Eliott's three sums](https://app.slack.com/archives/C0CR5PHT4LR/p1797709577446809), [October divisor atlas](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md), and the [two-shore matching continuation](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/research/fus-two-shore-matching-nine-clock-joint-law.md).

## A common carrier before taking carries

Partition the integer unit cells of a square of side T_{n-1}=n(n−1)/2 along both axes into intervals of lengths 1,2,…,n−1. The (i,j) rectangular tile has ij cells. Alternatively use the nested squares of sides T_k; the kth band has T_k²−T_{k−1}²=k³ cells. Thus both raw masses are literally the area of the same square. Chunking into groups of n inside tiles or inside bands gives different quotients; neither partition may discard its own remainder seam.

For n≥2 write C for the sum of floor(k³/n), M for the sum of floor(ij/n), and Z_s for the number of nonzero k mod n with k^s=0 mod n. Write W for the number of interior zero products (i,j) mod n, 1≤i,j<n. Reflection k↦n−k negates the cubic residue. Reflection i↦n−i negates the product residue. The least-residue sum is n/2 times the number of nonzero residues counted with multiplicity, whether or not the reflection has fixed points. Therefore

    B = T_{n-1}²/n = n(n−1)²/4
    C = B − (n−1−Z_3)/2
    M = B − ((n−1)²−W)/2
    2(C−M) = (n−1)(n−2) + Z_3 − W.

Next let H=ceil((n−1)³/n)−1 and R=sum_{t=1}^H floor(cuberoot(nt)), with integer cube root. On the (k,t) rectangle with 1≤k<n, 1≤t≤H, count points with nt≤k³ (column quotients, C) and with k³≤nt (row quotients, R). Their union is the rectangle; both include equality. Our choice of H leaves every floor(k³/n) intact (the top band has nonintegral (n−1)³/n). Hence

    C + R = (n−1)H + Z_3.

For prime n=p, Z_3=W=0 and H=(p−1)(p−2), which yields all three posted formulas, including the empty case p=2. No claim that the cubes permute residues is needed.

## What the older divisor balance sees, and what the floor sums see

The October archive counts proper nontrivial divisors: F total, U prime, S squarefree. Its prime↔nonsquarefree pairing for p²qr, ell↦p·lcm(p,ell), matches **labels**, not the points in their zero seams. In the multiplication table, the label d=gcd(i,n) gives phi(n/d) rows, each with d−1 zero entries. More finely the zero block with labels (d,e) is present iff n divides de and has phi(n/d) phi(n/e) cells. Geometrically it is a complete bipartite block. The cubic cut tests n|d³ instead and counts a whole gcd class once, with weight phi(n/d). In formulas,

    W = sum_{1<d<n, d|n} phi(n/d)(d−1)
    Z_s = sum_{1<d<n, d|n, n|d^s} phi(n/d).

The prime↔nonsquarefree label matching can now be drawn twice with two different attached marks: zero-product block area, and visibility in the cubic staircase. At p³ the cubic equality sees exactly labels p and p²; the square equality sees only p². At p²qr both equalities see only pqr: notably this label is **squarefree**, outside the three nonsquarefree partners. At p neither equality sees a label. The six p²qr shore labels of the matching thus have no cubic-equality marks even though all carry positive table-seam weight. At p³ both shore labels are marked by the cubic equality but only one by the square equality.

In particular the exact (Z_2,Z_3) signatures on the three balanced families are (0,0), (p−1,p²−1), and (p−1,p−1) respectively. The cubic-only points in p³ number p(p−1) and form one gcd stratum (label p). Example n=60=2²·3·5: W=241 so the product floor gets a correction of 241/2 relative to the zero-free formula, but Z_3=Z_2=1 and the equality wall is just k=30. This is the archive's unweighted 3↔3 match and a weighted 241-versus-1 distinction on the same board.

The square/cube distinction is not exclusive to F=U+S: with n=prod ell^a, Z_s+1=prod ell^(a−ceil(a/s)). Thus Z_2=Z_3 iff all a belong to {1,2,4}. Indeed equality requires the two ceilings to agree separately, and common value b requires 3(b−1)<a≤2b; only b=1,2 are possible. This gives a concrete limit on the two-wall observer: exponent four is invisible to the *difference* of square and cube walls. A fourth-power wall separates it: exponent four first hits at valuation one, whereas the cubic wall needs valuation two. In particular it is the square/cube equality, not absence of repeated-prime structure, that the signatures measure.

## Exact finite replay

For all n=2,…,180, directly enumerated 1,927,830 product tiles and 1,911,720 integer cube-root arguments; all boxed counts above checked, together with the divisor-weight formula for W. Sample (n,C,M,R,Z_3,Z_2,W,H): (5,18,12,30,0,0,0,12), (27,4554,4239,12354,8,2,28,650), (60,52186,50595,149713,1,1,241,3422). The general statements follow from the counting proofs, not from the replay.
