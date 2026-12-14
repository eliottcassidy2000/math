# One erased label in the two-bank Frobenius compiler

Start from [the one-seam two-bank construction](https://github.com/eliottcassidy2000/math/blob/5466fe38765a6631150b059a5099126101348ea3/research/weil_one_seam_two_bank_frobenius_difference_alphabet_20261214.md), [marked Frobenius instead of an ordinary count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md), and [relative finite-field factors before scalar readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/seven-sector-rule90-tournament-clock.md). This is robustness of the *two new marks per digit*, not recovery of a lost digit after already written marks are corrupted.

Let S⊂F₂^e be the palette (translate it to avoid zero). A nonzero digit d is realized by an unordered distinct pair with sum d, and all such pairs for that d are vertex-disjoint, since the partner of x is uniquely x+d. Losing any one available label therefore leaves a working alphabet exactly when every nonzero d has at least two pairs. More generally losing any t labels requires at least t+1 pairs for every nonzero d and |S|>t for the zero digit, which uses a repeated surviving label. The physical one-seam tournament and its ordinary Hamilton count need not change. If a label is already unavailable at initialization, choose any surviving label s for the sorted path in the three-path initial board and choose the two reversal marks with sum 1+s, to initialize the residue of the marked sum at 1.

## Exact small sizes, and a short spectral obstruction

The minimum cardinalities in residue degrees 3 through 7 are respectively **6, 9, 12, 18, 24**. Degree 2 is impossible with a nonzero palette. Degree 8 is between **34 and 40** by the proofs and explicit witnesses below; this is not an exact claim at 8.

Write n=2^e, s=|S|, and m_d=2+E_d for the unordered pair count at nonzero d, with E_d≥0. Necessarily binom(s,2)≥2(n−1). This suffices to prove the lower bounds in degrees 3, 4, 5 and 7; the palettes in the replay attain these bounds. In degree 4 there is also a complement explanation: start with a complement of size 7 containing a 6-point perfect pair cover (0,1,2,4,8,15). For any d the underlying perfect matching pairs the two shores, and the larger shore has exactly one more internal pair than the smaller. So the resulting 9-point shore has at least two.

For the stronger lower bounds put h=Σ_(d≠0) E_d and list those excess columns with multiplicity as a length-h word of group elements. At a nontrivial character χ, let t(χ) be the number of those columns with sign −1. The Walsh square of the indicator is
```
|fhat(χ)|² = s − 4 + 2h − 4t(χ).
```
The t's are weights of a binary linear code obtained by taking character signs on the excess columns. The transform itself is integer and has the same parity as s. Parseval sums its squares over all characters to ns, including s² at the trivial character. If the smallest nonzero weight a is present but all nonzero weights strictly between it and 2a are absent **and 2a is also absent**, distinct minimum words have intersection a/2. Their real Gram matrix is nonsingular, so there can be at most h of them. We use this only when the character code is injective (t=0 is forbidden for nontrivial characters).

- Degree 6, s=17: h=10 and the square is 33−4t, allowing t=2,6,8 only. Nontrivial squares sum to 799. With all but the weight-2 characters contributing at most 9, there must be at least 15 weight-2 characters, but the common-intersection bound is 10. Thus s≥18.
- Degree 8, s=33: h=18 and the square is 65−4t, allowing t=4,10,14,16 only. Nontrivial squares sum to 7,359. With all but the weight-4 characters contributing at most 25, there must be at least 41 weight-4 characters, but the common-intersection bound is 18. Thus s≥34.

At degree 5 equality has a rigid form. With s=12, h=4 and 16−4t is an even square, so t is 0,3,4. There cannot be two distinct nonzero codewords of weight at least 3 in four slots: their sum has weight at most 2. All four excess columns are therefore the same nonzero d. The Fourier transform vanishes at χ(d)=−1, forcing S+d=S. The quotient by d is a six-point set with every nonzero quotient sum occurring exactly once. After choosing an affine basis it must be (0,1,2,4,8,15): the sixth point must have weight 4, since a weight-2 point collides with a basis pair and a weight-3 point plus one of its bits also collides. Thus the 12-label palette is unique up to affine equivalence. In the displayed optimal 24-label example at degree 7, excess is likewise very localized: the seven excess shifts are a three-dimensional subspace minus zero, with four pairs on a punctured plane and six on its other coset, while every other shift has exactly two pairs. No uniqueness is claimed at degree 7.

For context, without erasures the group problem is ordinary radius-two linear covering; [the coding-theory length result at codimension seven](https://research.tue.nl/en/publications/on-the-structure-of-linear-codes-with-covering-radius-two-and-thr/) gives length 19, i.e. a 20-label palette after adjoining the reference label. The erasure loss raises this exact compiler budget to 24 labels without raising the physical vertex count. Neither this nor the unmarked count settles Chan–Pak or produces an absolute shtuka.

## Witnesses and deletion replay (JavaScript)

```js
console.log((() => {
const A4=[0,1,2,4,8,15];
const P={
 3:[1,2,3,4,5,6],
 4:Array.from({length:16},(_,x)=>x).filter(x=>![...A4,3].includes(x)),
 5:A4.flatMap(x=>[x^3,(x^3)|16]),
 6:[14,37,31,8,16,34,39,23,12,60,26,45,43,49,15,28,17,56],
 7:[108,60,2,11,73,40,35,65,15,8,86,53,79,82,112,67,81,127,109,84,113,22,89,57],
 8:[177,230,48,173,38,221,89,74,201,209,125,31,56,136,30,44,215,228,93,198,17,154,153,189,105,27,53,202,219,133,231,131,25,196,242,112,50,212,65,67]
};
return Object.entries(P).map(([e,a])=>{
 const n=2**e,c=Array(n).fill(0);
 if(a.includes(0)||new Set(a).size!==a.length)throw Error(e);
 for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)c[a[i]^a[j]]++;
 if(Math.min(...c.slice(1))<2)throw Error(e);
 for(const z of a){let b=a.filter(x=>x!==z),t=new Set;for(const x of b)for(const y of b)t.add(x^y);if(t.size!==n)throw Error(e+" "+z);}
 const hist={};for(const x of c.slice(1))hist[x]=(hist[x]||0)+1;
 return {e,k:a.length,hist};
});
})());
```
