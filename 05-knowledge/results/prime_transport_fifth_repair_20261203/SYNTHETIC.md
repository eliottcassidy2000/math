# The same limiting fifth readings can accompany different transport abscissae

**PROVED for synthetic local Frobenius assignments on the genuine prime support.** Fix \(0\le\mu<4/5\). In the fifth-power cell starting at \(a=j^5\) record the three incoming ABC counters and the next \(m=\max(1,\lfloor a^\mu\rfloor)\) letters at each eligible prime \(p\equiv1\pmod5\). There are two assignments of identity/nonidentity translations to these very primes with the following properties.

* For each cell, the count of each sign at every one of its observed records agrees between the assignments. Consequently the cumulative histograms of the records stored when primes arrive agree at **every fifth-power endpoint**.
* The full normalized fifth differences \(B_j\) of [FIFTH.md](FIFTH.md) tend to zero in both assignments. Every prime power carries the character of the appropriate power of its assigned affine element. The ineligible local traces and the ramified rule are unchanged.
* For the first assignment \(|D_0(t)|=O(1)\), so the sorted cost is finite for every \(\sigma>0\). For the second assignment its **exact convergence abscissa is \(4/5-\mu\)**. In particular, choosing \(\mu=1/10\) gives divergence even at \(\sigma=2/3\). The estimates below concern the abscissa and make no claim about convergence at that abscissa.

The individual real-valued samples of the two assignments can differ. Exactly read fifth increments are injective, as [ABC.md](ABC.md) proves. The present theorem shows how much discrepancy can live inside the cells when the available input is an asymptotic sample bound and matching histograms. It does not assign new Frobenius data to the golden number field. Retrospectively extending the word length of a previously stored prime also measures a different histogram.

## Choosing color proportions and rounding them to prime signs

In each cell \((a,b]\), \(b=(j+1)^5\), choose its most populated observed record. Call its \(N\) eligible primes the active list. The other eligible primes form a second list. Order each list by prime norm. If \(N\ge4\), partition the active list into four consecutive groups of sizes differing by at most one. Choose a real vector \(v=(v_1,\ldots,v_4)\) of maximum absolute coordinate 1 in the kernel of the three rows whose entries for group \(g\) are
\[
       N_g,\qquad \sum_{p\in g}\log p,\qquad
       \sum_{p\in g}\frac{\log p}{p}.
\]
Such a vector exists by dimension. It may be computed from the signed three-by-three minors. For \(p\ge11\) the minors for three ordered groups have the same nonzero sign by multilinearity: in the variable \(u=\log p\), the function \(ue^{-u}\) is strictly convex for \(u>2\). For \(N<4\) use zero proportions of signed excess throughout.

The reference split proportion is \(1/5\) at every eligible prime. In the second assignment prescribe \((1+v_g)/5\) on active group \(g\), and \(1/5\) on the other list. These are in \([0,1]\). To round either assignment, process the other list first, then the active list in each cell, carrying the total desired number of splits across cells. Assign a split when the floor of that total increases. The virtual ordering preserves the true norm order within each list. In every prefix of each list the count differs from its prescribed real expectation by at most one, and the same bound holds on a consecutive interval by subtracting two floor values.

The zeroth moment condition gives identical total real split mass in each cell in both assignments. They thus start the next cell in the same phase. Elements of the other list get exactly the same colors; the number of splits on the active list agrees, since all of it has one record. At each fifth endpoint there are exactly \(\lfloor n/5\rfloor\) positives if \(n\) eligible primes have been processed. Both signs occur infinitely often. Every ordinary norm prefix inside the cell is the union of a prefix in each list and the previous complete cells. This proves the bounded discrepancy for the reference assignment. In the altered assignment, for any two cutoffs \(s<t\) in the cell one has
\[
   D(t)-D(s)=\sum_{s<p\le t,\ p\ \mathrm{active}}v_{g(p)}+O(1)
\]
with an absolute constant. The integer weights are \(+4,-1\) in both assignments.

## What fifth samples see

Let \(S(t)\) be the signed first-prime sum with weights \(\log p\). In a complete individual cell the signed sum \(\sum a(p)\log p\) is \(O(\log b)\); the sum \(\sum a(p)(\log p)/p\) is \(O((\log b)/a)\). Indeed the prescribed real weights cancel exactly by the two other moment conditions, and rounding has bounded prefix error on each of two ordered lists. Partial summation against either monotone weight bounds the error. At fifth endpoints \(S(a)=O(a^{1/5}\log(2a))\) after summing the completed cells. At arbitrary cutoffs \(S(t)=O(t^{4/5}\log(2t))\), since only one more cell of width \(O(t^{4/5})\) can intervene. Both bounds apply to the reference by taking the real signed weights zero.

The first-power part of the cell increment is exactly
\[
   S(a)(1/a-1/b)+\sum_{a<p\le b} a(p)\log p\,(1/p-1/b).
\]
After division by \(2(a^{-1/2}-b^{-1/2})\asymp a^{-7/10}\), both terms tend to zero by the preceding bounds. For the higher powers, the eligible square term through \(t\) is exactly \(S(\sqrt t)\), since squaring a translation leaves its augmentation trace unchanged. Squares from primes \(p\equiv4\pmod5\) contribute \(4\sum_{p\le\sqrt t,\ p\equiv4\ (5)}\log p=\sqrt t+o(\sqrt t)\) by the prime number theorem in this fixed progression. The other square traces are zero. All powers of order at least three contribute \(O(t^{1/3}\log^2(2t))\) by the bounded characters. Thus the full higher-power cumulative sum is \(\sqrt t+o(\sqrt t)\). Its cell integral against \(t^{-2}dt\), divided by that same denominator, tends to one. Subtracting the one in the definition of \(B_j\) gives the promised limit zero. Only actual local power identities entered this calculation.

## What sorted prime transport sees

In a cell starting near \(X\), primes in one active record are spaced by at least \(c m\). Indeed the shared-word interval gives \(\|(p-q)\alpha\|\le6/(m+2)\) and bad approximation of the golden rotation gives \(\|(p-q)\alpha\|\ge1/(3|p-q|)\). There are at most \(5(m+2)\) possible joint records on the eligible progression. [Phase-cell bounds and counters](../growing_abc_prime_repair_20261203/ABC.md)

Consequently \(N\ll1+X^{4/5}/m\). The two-list prefix estimate and bounded starting value imply \(|D(t)|\ll1+X^{4/5-\mu}\). The identity \(E_\sigma=\sigma\int |D(t)|t^{-1-\sigma}dt\) gives convergence for \(\sigma>4/5-\mu\).

For the reverse inequality, the fixed-progression prime number theorem gives \(\gg X/\log X\) eligible primes in the complete fifth cells of \([X,2X]\). The two boundary cells lose at most \(O(X^{4/5})\) integers. There are at most \(C X^{1/5}\) cells, each containing at most \(C X^{4/5}\) integers. It follows that \(\gg X^{1/5}/\log X\) complete cells each have at least \(c X^{4/5}/\log X\) eligible primes, for a sufficiently small constant \(c>0\). In every such cell the largest record has \(N\gg X^{4/5-\mu}/\log X\) primes.

A group with \(|v_g|=1\) changes the signed count by at least \(\lfloor N/4\rfloor-O(1)\). Thus at some cutoff \(|D|\gg N\). On any subinterval of the same cell, bounded other-list error and active spacing imply \(|D(t)-D(s)|\le C(1+(t-s)/m)\). The cell length is at least \(c m(N-1)\); going into the longer side from the chosen cutoff leaves an interval of length \(\gg mN\) on which \(|D|\gg N\). Hence each selected cell contributes \(\gg mN^2\) to the crossing integral. Summing gives
\[
    \int_X^{2X}|D(t)|\,dt\gg_\mu
            \frac{X^{1+4/5-\mu}}{(\log X)^3}.
\]
Every \(0<\sigma<4/5-\mu\) therefore gives infinite cost. No prime-distribution theorem in individual short intervals was used.

The counterexample applies to a proof that uses only these observations and local power rules. The actual field supplies an entire completed Hecke function and its explicit formula, which enter the [rightmost-zero test](MESH.md). They exclude this synthetic implication failure and leave the numerical upper bound on the actual colors open.

The cumulative growth estimates also make the centered smoothed remainder well defined in these synthetic models, by integration of the prime-power discrepancy against \(t^{-2}\). Its constant drops out of all the observed increments.

**FINITE-EXACT checks, with ball arithmetic for the logarithms.** [synthetic_cells.py](synthetic_cells.py) tests five successive cells with \(m=5\). The finite variant uses a fixed rounding offset of one half to avoid ties and moves the last zero to three unmatched members of the largest record into the unmodified list so the four groups are equal. Both choices give the same bounded rounding errors used above. At \(j=16\) all endpoint records agree, while the actual maxima of \(|D|\) within that cell are 6 and 51. The normalized increments differ by approximately 0.0008393. The finite construction keeps the two assignments identical before \(12^5\), uses the modified assignments from all preceding tested cells when forming the differences, and counts every eligible prime in the five test cells.
