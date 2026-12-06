# A projective three-cycle on the twin-prime rail

Combines [the 648 carry](MOD12-PACKETS-48-648-VALUATION-CARRY.md), [the rational three-cycle](FIXED-POINT-THREE-CYCLE-GOLDEN-TORSION.md), [the earlier twin sandwich](../twin_sandwich_arithmetic_geometric_lift_20261205/README.md), [the finite-information Vitali comparison](../simplex_tournament_mod18_20261205/VITALI-OBSERVERS-AND-RANK36.md), and the exact-budget idea of the [AMM 12592 entry work](../amm12592-entry-proof-boxeph.md). This is a calculation of local structure and exact obstructions to particular moves, not a twin-prime infinitude proof.

## 1. Move the punctures, not the digits

For center \(x=6n\), write \(t=(x-1)/(x+1)\). The two ways a prime \(p\ge5\) can kill the pair become \(t=0,\infty\); the missing point \(x=\infty\) becomes \(t=1\). Thus the live centers modulo \(p\) are in bijection with \(U_p=\mathbb F_p^\times\setminus\{1\}\). The rail reflection \(x\mapsto-x\) becomes inversion. At any surviving \(x\), and any \(x'\equiv x\bmod p\), \(t(x')-t(x)\) has the same \(p\)-adic valuation as \(x'-x\), by the exact difference factor \(2/((x'+1)(x+1))\). The change of frame retains every higher digit locally.

The projective map \(\rho(t)=1/(1-t)\) cycles \(0,1,\infty\), so it permutes the survivors and has order three. Fixed points solve \(t^2-t+1=0\), i.e. are primitive sixth roots for \(p\ge5\). Therefore at \(p\equiv2\bmod3\) all \(p-2\) survivors form triples; at \(p\equiv1\bmod3\) two fixed points remain and all others form triples. The opening packets are \(3\) at \(p=5\), \(3+1+1\) at \(p=7\), \(3+3+3\) at \(p=11\), and \(3+3+3+1+1\) at \(p=13\). In \(x\)-coordinates the five-board triple is \(0\to-2\to 2\to0\). Equivalently the four units \(t\) at 5 are the golden multiplier group, with the identity removed. The three-cycle is a *projective permutation* of its three remaining settings, not an order-three element of \(C_4\).

At \(p=3\) the fixed-root equation has its repeated root at \(-1\bmod3\). In \(t=-1+3w\), the new \(w\) is \((1-w)/(2-3w)\equiv w-1\bmod3\), giving an actual split into three rotating children modulo 9, no fixed lift in \(\mathbb Z_3\). This is an auxiliary chart, not a mod-3 sieve test for the 6-rail.

An optional higher-prime golden overlay is exact when \(p\equiv1\bmod5\). Choose \(\xi\) of order five in \(\mathbb F_p^\times\), and identify the golden labels \(j\) with \(\xi^j\). A nonzero golden translation acts as multiplication by \(\xi^b\), a genuine five-cycle on this packet before puncturing. Removing \(t=1\) breaks it into a four-state path; other cosets of \(\mu_5\) keep their five cycles. Thus when the golden Frobenius is a nontrivial translation, the number of local admissible phases surviving all five placements (including the initial placement) is exactly \(p-6\); when it is trivial all \(p-2\) survive. The 11-board is the first example of the translation case for the repo quintic. This overlay compares chart actions, not a theorem predicting twin prime pairs from quintic splitting.

## 2. An exact common three-point skeleton for the rational quadratic

Use \(w=(z+1)/3\) on the old quadratic cycle. Then \(G(w)=(3w^2-2w-8)/4\) cycles \(-2,2,0\). The unique projective map \(M\) acting on the same ordered triple is
\[
 M(w)=\frac{2w-4}{3w+2}.
\]
Indeed \(\psi(w)=(w+2)/(2w)\) sends those labels to \(0,1,\infty\), respectively; \(M=\psi^{-1}\rho\psi\). Now subtract:
\[
G(w)-M(w)=\frac{9w(w-2)(w+2)}{4(3w+2)}.
\]
For \(w\in\mathbb Z_3\) not an anchor let \(a\) be the unique anchor congruent to it mod 3. The denominator and the other two factors are units, hence
\[
v_3(G(w)-M(w))=2+v_3(w-a).
\]
This is the exact first digit at which the projective and quadratic models split. The projective return has \(M^3=\mathrm{id}\) identically; the quadratic return gains one more digit than the one-step discrepancy by the calculation in the preceding note, \(v_3(G^3(w)-w)=3+v_3(w-a)\). Matching the three boundary labels does not determine the full return. The polynomial defect does.

On the rational twin rail itself, \(x\mapsto(x+3)/(1-x)\mapsto(x-3)/(x+1)\mapsto x\). For \(x\ge6\) the two other centers lie in \((-2,-1)\) and \((0,1)\). With reflection included, the six projective transforms still give only one positive integral 6-rail center. Thus this projective circle, unlike the contractive real branch on \([0,1]\), supplies cyclic recentering but not a move forward to a new rail integer. Its arithmetic bookkeeping explains why: if \(t=A/B\) in lowest terms, the three punctures are represented by \(A,B,A-B\). The projective permutations merely permute these three integers up to signs. For integer even \(x\), they are \(x-1,x+1,-2\) up to sign. No new prime \(p\ge5\) can enter the support, and none can leave.

## 3. The budget for actually composing two centers

Multiplying their cross ratios induces \(x\circ y=(xy+1)/(x+y)\). This is a different operation from cyclic recentering. For two live inputs at a prime \(p\), the product is dead exactly when the phases are inverse, or \(x+y\equiv0\bmod p\). The entire loss is one permutation matching on \(p-2\) settings. Over a finite bank \(P\), independent uniform inputs among live residue settings therefore give exact retention
\[
\prod_{p\in P}\frac{p-3}{p-2}.
\]
The product tends to zero with all primes. This is an exact loss budget, not a stochastic claim about actual twin primes. An adaptive carry must track the inverse collision after every merge.

An adversarial pool version is also sharp. For a population of centers such that *all* pair products including self-products survive, every projection into \(U_p\) must avoid \(-1\) and choose at most one from each of the \((p-3)/2\) inverse pairs. A Cartesian product of optimizers attains the bound \(\prod_{p\in P}(p-3)/2\) on pool size. With two distinct pools and only cross-products tested, the local projections of the first and the inverses of the second must be disjoint, so their sizes sum to at most \(p-2\). The maximum product of global pool sizes is \(\prod_{p\in P}\lfloor(p-2)^2/4\rfloor\), also attained by coordinatewise balanced partitions. These are analogues of a sharp budget with its binding row exposed; they say why a global closure assumption would fail much sooner than ordinary sieve admissibility.

## 4. The Vitali-like boundary and the actual stopping target

Let \(X=\prod_{p\ge5}\mathbb Z_p\). The infinite set of coordinatewise survivors is nonempty, compact, uncountable, and Haar-null: its finite-cylinder measures are \(\prod_{p\in P}(1-2/p)\), tending to zero. It contains the diagonal center 0. It contains **no other diagonal integer**: for \(n\ne0\), \(6n-1,6n+1\) are both of absolute value greater than 1 and coprime to 6, hence have prime divisors in the bank. A true twin pair vanishes here too, since when its own prime labels enter the bank they are counted as divisors. This is not a nonmeasurable Vitali set. The useful neighboring phenomenon is about choosing diagonal integer representatives before taking the limit. The union of integer translates of the survivor set is dense (it contains all diagonal integers) and still null, so almost every integer-translation class of \(X\) misses the compact survivor set altogether.

In any fixed surviving residue class \(n\equiv n_0\bmod W\) of a finite bank, the consecutive lifts \(n_0+W(k+j)\), \(0\le j<L\), can be made to have both flanks composite for any specified \(L\). Assign each of the \(2L\) flanks a different fresh prime \(\ell\nmid6W\). Each equation \(\ell\mid 6(n_0+W(k+j))\pm1\) gives one residue for \(k\bmod\ell\). CRT gives arbitrarily large \(k\) simultaneously, so the assigned divisors are proper. The same argument can prescribe the exact positive valuation at each assigned prime, using one more digit. No fixed prefix of the sieve can give a uniform run-length guarantee.

The meaningful cutoff for a given \(n\) instead moves with it: the pair is prime exactly when there is no hit from primes up to \(\sqrt{6n+1}\) (a possible self hit at the small boundary is irrelevant for \(n\ge1\)). The open step is control of the least positive lift relative to that growing cutoff. Neither compactness, projective recentering, nor the exact pair-product budget bounds that height. [Green–Tao's sieve paper](https://jtnb.centre-mersenne.org/item/JTNB_2006__18_1_147_0/) provides context for the distinction between sieve majorants and actual prime correlations.
