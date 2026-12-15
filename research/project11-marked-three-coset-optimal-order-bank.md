# Two candidate rows, one actual read, to order three marked Witt cosets

[Euler’s alternating row](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c020bcf59df7c43afd576e61a9b31f8fc67eea02/notes/project11-double-root-oriented-selector-precision.md) orders a near pair from a marked difference. For the [triple split chart](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/research/project11-synchronized-coset-witt-triple-root-cubic-gate.md), both symmetric pieces can already be recovered while the order is still unknown. Here is a sharp scalar orientation bank. This assumes the comparison exposes a chosen linear combination of the named coset means, not that the released selector does.

Let x₁,x₂,x₃ be the known unordered, distinct p-adic coset names assigned in an unknown order to three labelled slots. Put s=max_{i<j}v_p(x_i−x_j). The coset means N_i=(1/h)Σ_{labels in coset i} (label)^h are exactly the unknown ordered names, independent of the representative chosen inside a coset. For p≥7 one can choose, using only the unordered names, **one** of the two fixed scalar rows

    L₂ = N₂+2N₃,     L₃ = N₂+3N₃

and identify all six possible orders modulo p^(s+1). No observation consisting of integral polynomials in the names can do so at precision p^s, because swapping a closest pair leaves all named input values unchanged there. Also no single universally fixed integral linear row works for all triples at the optimal precision. Thus two candidate rows and one adaptive read are both sharp, with adaptation only to the unordered set.

## Why these two rows suffice

A comparison of two orders is either a transposition or a 3-cycle. A transposition multiplies the difference of its two names by one of the weight differences among 0,1,t; for t=2 or 3 these are units for p≥5. Thus the row sees that difference at exactly its depth.

Put d=min_{i<j}v_p(x_i−x_j), subtract one common residue lift, and divide the comparison vector by p^d. If the resulting residue names have two equal entries, all normalized 3-cycle differences are permutations of a vector with one zero and the other two entries opposite, so both rows see them: they are transposition directions at that digit. If the three residue names are distinct, the leading 3-cycle differences, up to sign, are coordinate permutations of the nonzero-coordinate vector v=(a−b,b−c,c−a), where a,b,c are those residues. Each has sum zero. For L_t to miss one of these directions, that direction must be proportional to (1−t,t,−1). The forbidden vector for t=2 has two equal coordinates, while for t=3 it has three distinct coordinates when p≥7. No single permutation orbit up to scalar contains both patterns. Thus at least one row sees **every** 3-cycle at its earliest possible digit, hence separates all six orders at the claimed precision. The test for which row to use is on the unordered residues, not a peek at the unknown answer.

Conversely a fixed linear row with coinciding weights already fails on a transposition at the first digit. If the weights are pairwise distinct mod p, their orthogonal direction in the sum-zero plane has all coordinates nonzero. Any such direction can be written as (a−b,b−c,c−a) with a,b,c distinct residues. Translate them together to make them all units; p≥5 leaves room. Lift that unit triple, with all pairwise differences units (or put it in one common unit ball at any chosen depth). Then this row misses one of the 3-cycle comparisons at its first possible digit. This proves that no candidate bank of size one is universal.

## The sharp p=5 exception

If the three pair separations have unequal valuations, the two-equal-residue case already proves that L₂ is enough at p^(s+1). If they have equal valuation s, all six outputs of any one integral scalar row are congruent mod p^s, and one more base-five digit has only five values. A single row needs precision p^(s+2). This extra digit is sufficient: start from weights (0,1,2), and lift the third weight to 2+5v. At the first digit no transposition ties. Within each parity class of three cyclic orders there can be at most one tied pair. Otherwise the row would annihilate the 3-cycle difference and its cyclic rotation. Those are independent in the sum-zero plane over F₅: the 3-cycle has characteristic polynomial X²+X+1 there, irreducible over F₅. Annihilating both would make the weights constant, a contradiction. So at most two next-digit equalities need to be avoided. Each forbids one value of v because the third coordinate of a distinct-residue 3-cycle difference is nonzero at depth s. Some v mod 5 avoids both. This proves exactness. Two separate scalar outputs at the first digit are a different tradeoff; the extra-digit statement concerns a single output.

The Bernoulli valuation from the symmetric read is used to learn the unordered coefficient and has no role in these orientation differences. Conditioning and orientation are deliberately separate comparisons. This says nothing about whether the source equalizer permits the two additional candidate rows.

## Three archive draws

- [Six-ray Kakeya transport](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/01-canon/theorems/THM-1154-six-ray-kakeya-resolution.md) has six equally good unmarked directions and a separate ordering constraint. The new row separates six orders without claiming one is intrinsically preferred.
- [Quartic pair-sum resolvent](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/04-computation/quartic_pair_sum_resolvent_discriminant_thm2758.py) groups pairs into correlated opposite blocks before taking a symmetric discriminant. Here the leading comparisons similarly split into transpositions and 3-cycles before the precision test.
- [Observer-coupled tournament perspective gap](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/07-reflections/lrc-observer-coupled-perspective-gap-s586.md) distinguishes the unlabelled structure from how a marked observer sees it. The unordered triple is freely supplied here; the precision cost belongs to the assignment of its names.

## Exact replay

The two fixed candidate rows cover every distinct residue triple for the listed primes 7 through 59 (114,976 triples); the one-weight lift check covers all 1,250 distinct-residue triples modulo 25.

```js
function checks(){
const perm=[[0,1,2],[1,2,0],[2,0,1],[0,2,1],[2,1,0],[1,0,2]];
const distinct=(a,M,w)=>new Set(perm.map(x=>(a[x[1]]*w[0]+a[x[2]]*w[1])%M)).size;
let large=0,small=0;
for(let p of [7,11,13,17,19,23,29,31,37,41,43,47,53,59]){
 for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let c=b+1;c<p;c++){
  if(Math.max(distinct([a,b,c],p,[1,2]),distinct([a,b,c],p,[1,3]))!==6)throw Error("two-bank");
  large++;
 }
}
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++)for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++){
 let x=[a+5*i,b+5*j,c+5*k],n=0;
 for(let t=0;t<5;t++)if(distinct(x,25,[1,2+5*t])===6)n++;
 if(!n)throw Error("p5");
 small++;
}
return {large,small};
}
console.log(checks());
```
