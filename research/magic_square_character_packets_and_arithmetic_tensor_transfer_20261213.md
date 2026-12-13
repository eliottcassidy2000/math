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
