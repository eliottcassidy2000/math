# Two external preprints, one sign-packet move

## Scope and source trail

- [OpenAI, Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex): its shared-index bound is built to survive a small real error and a high-valuation error at the same time. A shared bit at an equilateral triangle is priced at half the perimeter, 3/2, not the cost of a single pair read. The field-trace applications need a uniform comparison across the local descriptions; the planar pricing theorem by itself does not supply a global Diophantine height estimate.
- [OpenAI, Adelic comparison for tensors and Hodge filtrations](https://github.com/openai/math/blob/main/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex): the rectangular analogue of a determinant price budgets the expected local gaps by the height, under its stated hypotheses. This fits the older [integral comparison thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797099077354929): congruence ranks or valuation orders alone miss a residual unit direction. It is a method to investigate, not an identification with an absolute shtuka.
- [Christopher D. Long, Exceptional equations and effective enumeration for magic squares of squares](https://hexagonmath.org/pdf/2612.01455v1): on the central-root-one chart project onto sign characters of the eight off-center roots, strip the factor ab forced by the repeated-entry axes, and descend to the invariants a²+b² and a²b². The paper proves a degree conversion and describes a conditional enumeration through the surface and then its curves. It does not report the exceptional polynomial or prove rational nonexistence. In the proof, the singular points of the exceptional curve union are retained separately before normalizing, so one does not presume preservation of their fields under lifting.

## An all-dimensional local packet calculation

In the magic-square chart write the eight square conditions as 1±a, 1±b, 1±(a+b), 1±(a−b). At any odd prime p the repeated point (a,b)=(0,0) has all eight radicands equal to 1. Each of its 2^8 independently signed root choices lifts over every point (a,b)∈pZ_p², with a unique root for each radicand of each specified sign modulo p. This is Hensel's lemma applied to X²−u, since 2X is a unit. Over Q₂ use 8Z₂² instead: all radicands belong to 1+8Z₂, the group of odd squares, and each has exactly two roots, distinguished by their value modulo 4. Away from a finite union of collision lines, the nine entries are distinct. Those lines have Haar measure zero.

More generally, count A_p normalized residue pairs where all eight radicands are **nonzero** quadratic residues. On that locus the signed root chart splits into 256 sheets over each parameter cell. At precision p^e it has exactly 256·A_p·p^(2e−2) points, and each sign character still projects independently because 256 is a unit in Z/p^e. Remove collisions either by explicit conditions at the output precision or only at the completed points; the two counts need not agree.

This gives a precise test for the older magic-square/tournament direction. Arbitrarily precise local sign charts, with genuinely distinct entries over each local field, coexist at every finite set of places and also over the reals (take small generic a,b). Thus there can be no proof of nonexistence from finding a single empty local chart, even though many small primes see only repeated entries at the first digit. The global challenge is to force one rational pair to live in all the charts, at a controlled height. This makes the two different proof moves explicit: the sign-character projection extracts local coefficients without combining the sheets; an adelic comparison or effective exceptional equation would have to couple those coefficients across places.

### Exact small-prime replay

The first column below is the number of pairs with eight nonzero square radicands, including repeats. The second requires that the nine entries are already distinct at the first digit (but permits zero). In particular 23 allows a nonzero pair with both coordinates nonzero among the first-digit candidates, but no fully distinct grid. The first odd prime allowing a fully distinct residue grid is 59; it has eight such pairs, one orbit under sign changes and exchange. This is a finite check, not a claim about all primes.

```js
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
for (const p of primes) {
 const mod=x=>(x%p+p)%p;
 const S=new Set(Array.from({length:p},(_,i)=>mod(i*i)));
 let A=0, distinct=0, cross=0;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
   const R=[a,b,a+b,a-b].flatMap(t=>[mod(1+t),mod(1-t)]);
   if(!R.every(x=>S.has(x)))continue;
   if(R.every(Boolean)){A++; if(a&&b)cross++;}
   if(new Set([1,...R]).size===9)distinct++;
 }
 console.log(p,A,distinct,cross);
}
```

The minimum 59 concerns odd primes below and including 59; reduction at 2 cannot have nine distinct entries. It should not be used as an obstruction requiring rational grids to retain distinctness on reduction. The exact p-adic lift above explains why such an argument fails.


## Exact first collision-free precision

Let k(p) be the first exponent at which a normalized magic grid of square *residues* modulo p^k can have nine distinct entries. Then:
- k(2)=7.
- k(3)=k(5)=k(7)=3.
- k(p)=2 for all primes 11≤p<59.
- k(59)=1.

For p=2, the complementary values 1±a and 1±b sum to 2, forcing both values odd modulo 4; consequently any solution modulo 8 has a,b divisible by 8 (odd squares are 1 mod 8). Thus there are at most eight distinct residues in the required class until modulus 128. At modulus 128 choose (a,b)=(8,24), so the nine offsets are precisely the nine distinct multiples 0,±8,±16,±24,±32. Every entry is 1 mod 8, hence squares lift over Z₂.

For 3 and 5 the replay modulo p gives only (0,0); at modulus p² none can be distinct because all nine lie in the same residue class with just p possibilities. For 7 the residue pairs are (0,0),(±1,0),(0,±1). In any nonzero case, symmetry reduces to (1,0). Three of the forms 1−a and 1−a±b are then divisible by 7 and, if squares modulo 49, all must vanish modulo 49. They collide. At p³ for each of these three primes choose (a,b)=(p,3p) to get the nine different multiples of p from −4p to 4p as offsets, with all entries units congruent to 1 mod p.

For all p≥11 a nonzero a mod p with 1±a nonzero squares exists. The conic X²+Y²=2 has p−χ_p(−1) points (parametrize by lines through (1,1) and add the points at infinity). At most eight have XY=0 or X²=Y², leaving a point for p≥11. Lift any a so chosen and take b=p. Modulo p² there are three separated residue clusters centered at 1,1±a and each has the three entries with offsets 0,±p from its center. Hensel gives all entries as squares. The first-digit replay supplies the remaining sharpness. In particular the eight square conditions can be locally satisfied with distinct values already at moduli 27 and 128 in the ternary and dyadic cases, respectively.

## Count the smooth, collision-free packets in every precision (p≥7)

Let A_p count smooth parameter classes (all eight radicands nonzero squares), and C_p count those classes with a collision, including the origin. The eight collision lines are a=0, b=0, a=±b, a=±2b, b=±2a. At p≥7 their reductions are distinct. A nonzero colliding residue class has one collision constraint; among the p^(2e−2) lifts, exactly p^(e−1) still satisfy it. At the origin, write (a,b)=p(a',b'); the union of the eight collision lines modulo p^(e−1) has size 8(p^(e−1)−1)+1 because each line has p^(e−1) elements and two different lines intersect only at zero. Hence the exact number of smooth distinct parameter pairs modulo p^e is
`A_p p^(2e−2) − (C_p−1) p^(e−1) − [8(p^(e−1)−1)+1]`.
Multiply by 256 for signed roots. This excludes residue classes with vanishing radicands and so does not pretend to count the singular packets. It measures the full loss from collisions in the part where every root-sign chart lifts uniquely.

## The dyadic seam needs two carry bits, not eight

Fix e≥3 and representatives a₀,b₀ divisible by 8, with parameters fixed only modulo 2^e. Choose a sign modulo 4 for each of the eight roots and choose the actual roots of the representative radicands with those signs. A raw solution modulo 2^e has one extra bit per root: it differs from the chosen representative root by 2^(e−1)cᵢ modulo 2^e. Write the next parameter digits as a=a₀+2^e A and b=b₀+2^e B modulo 2^(e+1). In the order a,−a,b,−b,a+b,−a−b,a−b,−a+b the liftability criterion is exactly

`c = (A,A,B,B,A+B,A+B,A+B,A+B)  in F₂^8.`

Indeed adding 2^(e−1)cᵢ to an odd root changes its square by 2^e cᵢ modulo 2^(e+1); conversely, take any exact parameter lifts with those two next bits and their roots of the chosen signs. They produce exactly the required residue vector. Consequently 256×4=1024 out of 4^8=65536 raw root packets lift, a factor of 64, with the base parameter residues fixed. If the exact parameters are fixed there is just one carry vector per sign pattern. Allowing exact parameters to vary after the next digit also lets one avoid every collision line, even if a collision is still present at the output precision. There is no local nonexistence claim.

The shared register is a binary [8,2,4] code. It has three views, A, B, A+B, with multiplicities 2, 2, 4. Linear projection or six parity checks suffice for an exact complete-packet test. For reconstruction with a possibly wrong *carry report* (the signs are retained separately), five physical root probes are necessary and sufficient, even allowing adaptive choices in the lower bound. Read the first two views twice each and the third once; the punctured code has distances 3,3,4. With only four probes, even adaptively, each of the four states needs five distinct transcripts (all true, or the unique lie at any one probe); these disjoint sets cannot fit in sixteen transcripts. With no lies two independent views suffice and one cannot suffice. The complete eight-coordinate register corrects one error and detects up to three errors when used solely for detection.

This is not peculiar to these eight forms. For affine radicands congruent to 1 mod 8 throughout the cell, form the binary matrix of their linear coefficients. At every e≥3 the admissible next-root bits constitute its image, regardless of the chosen signs. Thus the raw-to-liftable overcount is exactly 2^(number of root conditions − binary rank), and physical probes correspond to selecting rows. Identical linear information can have very different one-error costs depending on which views are actually repeated. The signs are independent sheet data, not part of this noise correction.

### Centered-cell collision census and first separation

For an odd prime set (a,b)=p(x,y) and for p=2 set (a,b)=8(x,y). Let D_p(r) count normalized pairs modulo p^r whose nine square entries are distinct at the corresponding output precision. Then
- p=3,5: D_p(r)=p^(2r)−8p^r+15 for r≥1;
- p≥7: D_p(r)=p^(2r)−8p^r+7 for r≥1;
- p=2: D_2(1)=0 and D_2(r)=4^r−12·2^r+32 for r≥2.

To count collisions, separate the zero vector and group other vectors by their minimum coordinate valuation. A primitive direction at remaining depth s accounts for φ(p^s) pairs. For odd primes the eight primitive difference kernels give 4, 6 or 8 distinct directions at depth 1 for p=3,5 or p≥7, respectively, and eight at every depth ≥2 (no determinant of two distinct directions is divisible by an odd prime squared). For 2, differences in the axis and diagonal directions also occur doubled, so those four kernels are read at depth s−1. The four remaining slope-2 and slope-1/2 directions are read at depth s. The resulting counts of bad primitive directions at s=1,2,≥3 are 3,6,12: from s=3 on each of the four shallower kernels has two lifts, while the four deeper kernels are distinct and avoid those lifts already mod 4. Summing the bad direction count times φ(p^s) and adding the zero vector gives the formulas.

At the first dyadic separating precision (mod 128) there are exactly 96 centered parameter pairs. Every distinct parent has all four children distinct, so for r≥4 exactly D_2(r)−4D_2(r−1)=12·2^r−96 pairs first become distinct at depth r. Each such pair contributes 1024 liftable sign-and-carry packets at that output precision. Equivalently for Haar random (x,y), if R is the first depth of full separation then P(R>r)=12/2^r−32/4^r for r≥2, with P(R>0)=P(R>1)=1. The mean first output exponent is 3+E[R]=25/3. These count the centered cell, not the other residue charts.

The reusable proof move is to keep the sign sheets separate, read shared carry information through a small code, and charge the least precision at which the collision constraints separate. This treats the finite overlap as an explicit comparison without assuming any global height bound or the existence of the exceptional equation.
