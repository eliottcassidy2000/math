# Why 20, 400, 57, and −31 meet in the same divisor/geometry chart

Companion to [the earlier aliquot 20 note](../aliquot20_fermat_mersenne_sandwich_20261205/README.md), [the F=U+S divisor grammar](../trijection_reset_20261020/arithmetic.md), [the +400 spread model](../moore57_nonlinear_tournament_pencils_20261124/pointed-spreads.md), and [the split/nonsplit Fermat clock](FERMAT-SPLIT-CLOCK-AND-18-DEGREE-HEXAGONS.md).

## 1. The 20 balance uniquely survives a square lift in its family

Here \(s(n)=\sigma(n)-n\) is the aliquot sum, and \(s(n)-1\) omits the lower endpoint 1. Thus \(2+4+5+10=21=1+20\) is exactly \(\sigma(20)=2\cdot20+2\), or \(s(20)=22\). The proper divisor pairs \(2,10\) and \(4,5\) contribute 12 and 9, summing to the two endpoints' 21. For any \(n=2^a p\) with \(p\) odd prime, the same balance says \(p=2^{a+1}-3\), whose first case is \(a=2,p=5\).

**Claim:** 20 is the only member of that prime-core family for which \(\sigma(n^2)\) is square. Let \(u=2^{a+1}\). Its two local factors are
\[
A=2^{2a+1}-1=u^2/2-1,\qquad B=p^2+p+1=u^2-5u+7.
\]
They coincide only for \(u=2,8\), and only \(u=8\) is admissible. More generally \(\gcd(A,B)=\gcd(A,5u-9)\) divides 31: modulo this gcd, \(u^2\equiv2\) and \(5u\equiv9\), giving \(81-50=31\). The gcd is 31 iff \(u\equiv8\bmod31\). If the gcd is 1, a square product would require \(A\) square, but \(A\equiv7\bmod8\). If the gcd is 31, a square product requires \(A/31\) square. Because 2 has order 5 modulo 31, set \(m=(2a+1)/5\), a positive odd integer. Then
\[
A/31=(32^m-1)/(32-1).
\]
For \(m>1\) this is excluded by the square case of Ljunggren's theorem (the only positive base examples with length greater than 2 are bases 3 and 7; see the [literature summary in Bugeaud–Mihăilescu](https://journals.msp.org/mscand/article/download/659/658)). Thus \(m=1\), \(a=2\), and indeed
\[
\sigma(400)=\sigma(2^4)\sigma(5^2)=31\cdot31=961.
\]
The two local factors are an actual balance; the shared prime 31 rules out every accidental square built from unequal factors in this family.

## 2. A literal +400 through F=U+S and a projective cut

The \(F=U+S\) counts here mean interior proper divisors, prime divisors, and squarefree interior divisors, respectively. For \(7^3\) they are \(2=1+1\): \(\{7,49\}\) is the squarefree part plus one tagged prime copy. Now
\[
343=7^3,\qquad s(343)=1+7+49=57,\qquad
\sigma(343)=343+57=400=20^2.
\]
These are the affine chart, infinity plane, and whole point set of \(\mathrm{PG}(3,7)\). In general \(|\mathrm{PG}(d,p)|=\sigma(p^d)\); its chart at infinity has size \(s(p^d)\). For \(d\ge2\), Ljunggren's square theorem picks out exactly \(\mathrm{PG}(3,7)\) and \(\mathrm{PG}(4,3)\) among these projective point totals with prime field order: \(400=20^2\) and \(121=11^2\). The other repunit example directly reintroduces 11; \(\mathrm{PG}(2,3)\) is the 13-point precursor. This is a combinatorial realization of the divisor sum: the cells of successive affine dimension have sizes \(1,p,\ldots,p^d\).

The aliquot balance and divisor-count balance are different constraints. At \(20\), \((F,U,S)=(4,2,3)\); at \(400\) the grid \(5\times3\) gives \((13,2,3)\), leaving eight beyond the \(U+S\) count. At \(343\) the \(p^3\) balance is exact. The sigma chain and second aliquot fork are
\[
343\xrightarrow{\sigma}400\xrightarrow{\sigma}961,\quad
s(343)=57,\qquad s(400)=31^2-20^2=11\cdot51=3\cdot11\cdot17=561.
\]
The last number is the first Carmichael number (its distinct prime factors' predecessor sizes \(2,10,16\) divide 560). This is a literal square-difference bridge from the old 20 to 11 and the Fermat prime 17, not a construction of any graph.

The two sigma preimages in the chain are each unique. For target 400, enumerate prime-power local factors dividing it: for \(p=2\), no positive exponent yields a divisor; for odd \(p\), even exponents give odd factors and none divides 25. Exponent one gives 4,8,20,80,200 from \(3,7,19,79,199\); exponent three gives 40 and 400 from 3 and 7; exponent five gives no factor (364 is the only candidate below 400); any higher exponent is too large. Apart from 400, the factor 200 would need a local factor 2, which does not exist. Otherwise two factors containing 5 would need at least \(20\cdot40>400\). For target 961, the only proper nontrivial local factor allowed is 31 (arising exactly from 16 and 25), and no prime power alone gives 961. For the latter check: \(p=2\) gives a number \(2^{a+1}-1\); for odd \(p\) only even exponents can give an odd sum; the quadratic sum \(p^2+p+1\) does not take 961; at exponent four the only primes with sum at most 961 are 3 and 5, whose sums are 121 and 781, and exponent six already gives at least 1093. Thus the only preimage of 961 is \(16\cdot25\).

## 3. In the projective Moore model, infinity forces a new 42-strip rule

This is conditional on modeling a hypothetical Hoffman-tight 400-coclique by the actual points of \(\mathrm{PG}(3,7)\) with all projective lines as the blocks. A general Steiner \(2-(400,8,1)\) model need not be this one, and a hypothetical Moore graph need not have a 400-coclique. See [the earlier projective proposal and constraints](https://ajc.maths.uq.edu.au/pdf/77/ajc_v77_p373.pdf#page=1). The auxiliary graph \(H\) on the 2850 line vertices has the identity \(H^2+H=49I+D\), where \(D\) tests disjointness of two lines. Hence a line and its 49 auxiliary neighbors form a spread partitioning the 400 points: their blocks are pairwise disjoint by the common-neighbor rule.

Fix the infinity plane \(\Pi\). Every spread contains **exactly one** line of \(\Pi\): two such lines intersect, while zero would cover only 50 of the 57 points at infinity because each affine line contributes one. Assign each affine line its unique auxiliary neighbor at infinity (its owner). For every infinity line \(\ell\), the owner fiber has 49 affine lines, one for each direction outside \(\ell\): its spread covers each such point at infinity exactly once. Equivalently, for each fixed direction, the 49 parallel affine lines map bijectively to the 49 infinity lines not through that direction. This immediately excludes any nonidentity affine translation as a symmetry of *this* projective completion: it fixes every infinity line, so in each direction the bijective owner map would force every affine line to be fixed. A translation can fix the lines of its own direction, not every direction.

For two different infinity lines \(\ell,m\), seven of the 49 directions in the first owner fiber lie on \(m\), since \(\ell\cap m\) omits one of the eight points on \(m\). Those seven affine lines intersect \(m\) and cannot have a common \(H\)-neighbor with it. Each of the other **42** lines is disjoint from \(m\) but not its \(H\)-neighbor, so has exactly one common \(H\)-neighbor with \(m\), in the second owner fiber. Apply the same reasoning in reverse: between the two owner fibers there is a matching of precisely 42 across 49 slots, with seven named holes per side. Thus \(\sigma(20)=42\) comes back as a concrete comparison size on the proposed 400 board, selected by its infinity geometry. This does not make the pointed spreads globally compatible. It gives a chart of 57 fibers whose 42-strip matchings and prescribed seven holes are search constraints.

## 4. Why −31 is next to the Fermat 32-block without being that block

At 6 the first quadratic norm has signed value \(-31=1-32\). The known five Fermat primes have 32 Boolean masks, or 31 nonempty polygon masks. A sixth copies **all 32** masks, including the old empty mask (which becomes the new prime itself), as in [Gauss–Wantzel](https://www.numdam.org/item/JMPA_1837_1_2__366_0/). At the observed prime 31, the **nonsplit** norm-one group really is cyclic of order 32. For a hypothetical new Fermat prime, the larger **split** cyclic group of phases would contain a unique order-32 subgroup. That is an actual common cyclic scale, although the Boolean choice group on five independent Fermat factors is \(C_2^5\), not this cyclic group.

The exact phase which produces the observed hit at 31 has order eight. Indeed \(z_0=10/9\equiv8\pmod{31}\) and \(z_0^2-2=0\). In the nonsplit cyclic order-32 group its fourth roots have order 32; after tracing, the four distinct two-step prehistory values solving \((z^2-2)^2-2=8\bmod31\) are \(4,9,22,27\). They correspond to original rail indices \(n\equiv4,3,17,29\bmod31\), and first hit the puncture at depth three rather than depth one. The negative \(31\) in the old chart and the potential new Fermat prime therefore organize opposite tori at the same 32-state scale. This does not force another Fermat prime or justify conflating the clock with the constructible polygon masks.
