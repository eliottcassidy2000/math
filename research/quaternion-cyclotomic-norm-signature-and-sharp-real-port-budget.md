# The finite quaternion frame remembers only parity of the real signature

The [dyadic witness at Q16](https://github.com/eliottcassidy2000/abstract-structures/blob/975b1738f73a731be1615998fbae92471c7ff5a5/research/quaternion-marked-rank-dyadic-obstruction-disappears-at-eight.md) solves the marked equation c·bar(c)=−1 at every finite place starting at rotation order eight, although the same equation fails at infinity. This note varies the central square through units and prices the resulting archimedean read. Compare the [marked pentagon and mixed pressure tensor](https://github.com/eliottcassidy2000/math/blob/93acb9a384deae2dd6facebfa9d00eea9a6ce3d9/research/nemenyi-tournament-pentagon-mixed-pressure-tensor-smith.md) and the [Latin-sheet Arf-sign budget](https://github.com/eliottcassidy2000/abstract-structures/blob/540b61dc35587b8077cf13df28e8874e8aaa0979/concepts/coherence-vs-cost/latin-tournament-arf-sign-sharp-loop-budget.md). Here the query is a named real embedding of a unit, not a binary-loop square in the Arf model.

## The complete signature dictionary

Let M=2^s with s≥3, K=Q(ζ_M), F=K^+, and d=[F:Q]=2^(s−2). For u∈O_F^× keep multiplication by ζ_M and require a conjugate-semilinear square b²=u on one cyclotomic line. This is exactly N_(K/F)(c)=u. Only u=−1 gives the original quaternion group relation; for arbitrary u this is a twisted semilinear comparison, not a claim of a new finite presentation.

- At every odd finite place a one-line integral solution exists. K/F is unramified or split there, so the local norm on units is onto. At a nonsplit unramified odd place one may lift a finite-field norm solution and correct by a square root of the fixed unit congruent to one modulo the residue characteristic.
- At the unique place over 2, a one-line integral solution exists **iff** the number of negative real components of u is even. Indeed K=F(i); the local quadratic norm criterion and Hilbert reciprocity (see [Milne, Class Field Theory, Hilbert symbols and global product formula](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)) make the dyadic norm symbol the product of the real signs, as every odd finite symbol is +1. A solution for a unit in the dyadic field is a unit, since K/F is totally ramified there and valuation of the norm is the residue degree times valuation.
- Global one-line **integral** gluing exists iff u is totally positive. Necessity is the complex absolute square at each real embedding. Sufficiency here is stronger than a mere field norm: every totally positive unit in this F is the square of an F-unit. The elementary signature proof just below gives this. If any real sign is negative, the least global K-rank is exactly two: on two lines use b(x,y)=(u·bar(y),bar(x)), an integral map. Equivalently, a hypothetical odd-rank solution would have determinant norm u^rank and is therefore impossible at that negative place.

In particular the all-finite one-line test leaves **2^(d−1)** different real sign patterns, not just the two constant signs. At rotation order 16, u=1+√2 has two positive and two negative real components, so both the all-positive frame and this mixed-sign obstructed frame pass every finite existence test. This compares one-line **existence** only, not equality of all local matrices or all dyadic readings.

### Explicit independent signatures

Maximal signature rank here is classical (Weber; see the 2-power case of [Dummit–Dummit–Kisilevsky](https://arxiv.org/pdf/1809.02185)). For an explicit cyclic generator of signs, take the real unit
`v = ζ_M^(-1)(1−ζ_M³)/(1−ζ_M) = 1+ζ_M+ζ_M^(-1)`.
It is a unit by the norm of the cyclotomic quotient. Label embeddings by odd b with 1≤b<M/2. The sign is negative exactly for 3b>M. Of the d positions, floor((M+3)/6) are below this cutoff, an odd number since M≡4 or 8 mod 12. Since d is even, v has odd negative weight. The embeddings are cyclically permuted by the class of 5, which generates (Z/MZ)^×/{±1} (v₂(5^(2^j)−1)=j+2). Encode the sign vector as a polynomial in F₂[X]/(X^d−1). Its odd weight says it is nonzero at X=1, hence a unit since X^d−1=(X−1)^d. The d cyclic translates are a basis. Products of the corresponding conjugate units realize every sign pattern. By the Dirichlet unit theorem O_F^×/(O_F^×)² has order 2^d, so this signature map is an isomorphism on square classes and total positivity is exactly the square-unit condition.

## Sharp reads when all finite places pass

Assume the finite norm tests pass and each read reports the sign at one named real embedding. The possible inputs are **all even binary vectors** of length d, and the task is to distinguish zero from nonzero. A fixed bank of signs may repeat a sign only where the model permits repeats.

- **Clean: d−1 reads.** The last bit is parity of the others. On the all-zero transcript leaving two positions unseen misses an actual even two-sign obstruction.
- **One erasure: d fixed distinct reads.** Any d−1 surviving coordinates suffice, and erasing one of only d−1 initial reads leaves two unseen.
- **One wrong answer, repeats allowed: d+1 adaptive reads.** Read all d once. Weight zero certifies zero; weight at least two certifies nonzero. If the report has a unique one, reread that coordinate. If the two reports there are both one the answer is nonzero. If the reread is zero, any true nonzero even input would need at least one more wrong report (either at the other positive coordinate, or at two other coordinates if the disputed coordinate is really zero). For sharpness at d≥4, on the all-zero transcript a strategy capped at d reads must see every coordinate once: two omitted coordinates are undetectable, and if one is omitted all others must be read twice to catch every paired obstruction despite a lie. Now report one on the final read, with all earlier replies zero; both the true zero input and a weight-two input are consistent with at most one lie. At d=2 the two possible inputs are 00 and 11, requiring three reads.
- **One wrong answer, fixed bank: 2d−1 reads.** For repetition counts a_j the distance from zero to the nearest alternative report word is the sum of the two smallest a_j. It must be at least three to separate the one-error balls. One count one and all others two is optimal: if the smallest is zero all others must be at least three; if all counts are at least two the cost is larger. Without repeats, the obstruction cannot be decided in this error model.

These are exact read budgets in a comparison family. Pentagon coherence does not infer the omitted real signs; conductor and mod-2 comparisons do not make the family a global arithmetic shtuka.

```js
for(let s=3;s<=10;s++){let m=2**s,d=m/4,a=1,mask=0n,r=0;for(let j=0;j<d;j++){let b=Math.min(a,m-a);if(3*b>m)mask|=1n<<BigInt(j);a=5*a%m;}
let basis=Array(d).fill(0n),v=mask,F=(1n<<BigInt(d))-1n;
for(let j=0;j<d;j++){let w=v;for(let k=d-1;k>=0;k--)if((w>>BigInt(k))&1n){if(basis[k])w^=basis[k];else{basis[k]=w;r++;break;}}v=((v<<1n)&F)|(v>>BigInt(d-1));}
if(r!==d)throw Error([s,r]);}
console.log("full signature rank at all eight tested rungs");
```
