# Unordered overlapping binary fold retains the entire word up to reflection

The [shared-center four-row bound](https://github.com/eliottcassidy2000/abstract-structures/blob/584e70dfb77a22368e1417c56c136d0aa26ede68/abstract-concepts/gilbreath-shared-center-eight-widened-gaps.md) and [sharp reflection roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md) motivate keeping the full *unordered comparison tree*, not only its scalar apex.

## Definition and exact classification

For a word w=a_1...a_n over any alphabet, define F(a) to be the named letter and F(w) to be the unordered pair (multiset) of F(a_1...a_(n-1)) and F(a_2...a_n). The two children overlap rather than forming a disjoint partition. This is the full binary absolute-difference computation tree with comparison direction forgotten at every gate, but leaves retained.

**Theorem:** If n>=2, two words of length n have equal F precisely if they are identical or reversed, or if n is odd >=3 and they are the two phases of an alternating word on two distinct letters.

Proof by induction. The n=2 case is an unordered pair of letters. Since reversal preserves every F, reverse the second word if necessary to align its prefix child with the first word's prefix, and suffix with suffix. By induction each aligned child is either the same, reversed, or an odd-length alternating phase switch.

First, suppose no alternating phase switch is used. If both children are equal, the words are equal. If only the prefix is reversed, overlap consistency forces the prefix to be a palindrome: the interior positions match their reflected positions and the far endpoint forces the first endpoint to match. The suffix-only case is symmetric. If both children are reversed, on common positions 1<=j<=n-2 in zero-based indexing the second word simultaneously has letters x_(n-2-j) and x_(n-j). This forces x_i=x_(i+2) for every i, so it alternates. At even n the reversed children retain the original phases; at odd n the phases can swap.

Finally suppose the prefix uses a nontrivial alternating phase switch. Then n is even >=4; the original prefix is A B A ... A and the new prefix is B A B ... B. The suffix cannot be unchanged since the overlapping letters differ. It cannot be reversed either, since at zero-based position n-2 the new prefix has B but the reversed suffix has x_2=A. Hence the suffix must also be an alternating phase switch. This forces the entire old word and new word into the two opposite alternating phases, which for even n are reversals. The case where only the suffix initially has a phase switch follows by reversing both words. Conversely all stated symmetries preserve F: reversal by induction; odd alternating words have equal unordered pairs of the two opposite even-length (mutually reversed) phases. This proves the classification.

For an alphabet of q distinguishable letters, the exact quotient cardinality is
    (q^n + q^ceil(n/2))/2 - [n odd >=3] q(q-1)/2.
The first term is reversal orbit-counting; the correction identifies exactly one pair of distinct palindromic alternating words per unordered pair of letters. In particular binary n=3,4,5,6 gives 5,10,19,36. At length six the 64 raw words give 36 classes: this is a separate involution from the size-five tournament tiling metagraph's 64-to-10 map, not an identification of the two.

## A recursively computable transport bound

For numerical labels, define T_1(x,y)=|x-y| and for the two equal-length child words of x and y set
    T_n(x,y) = min(T_(n-1)(x_left,y_left)+T_(n-1)(x_right,y_right),
                   T_(n-1)(x_left,y_right)+T_(n-1)(x_right,y_left)).
This is the minimum L1 leaf transport cost over all swaps at the internal binary-tree nodes. It is a pseudometric on words, and becomes a metric on the quotient just classified: triangle inequality follows by composing tree permutations (isometries on the leaf L1 vector); zero means the trees are isomorphic with named leaves. It never underestimates the absolute difference of the two scalar Gilbreath outputs, because ||a-b|-|c-d|| is bounded by both |a-c|+|b-d| and |a-d|+|b-c|.

In particular for two adjacent words of length n, zero transport is possible only when the full length n+1 source is palindromic, or n odd>=3 and it alternates. This is a complete classification of exact structural zero *without scalar cancellations*. Ordinary abs-difference apices can be zero far more often: the transport test is sufficient, not necessary for numeric zero. Applying it on later rows can detect scalar cancellations already earned below.

For a quantitative cone bound one may keep a fixed bank of distances between cells at offsets 1 through K, rather than enumerating isomorphic tree classes. Let D_r(i,k) bound |a_r(i)-a_r(i+k)| and D_r(i,0)=0. At row r+1 use
    D_(r+1)(i,k) <= min(
       ordinary box bound at row r+1,
       D_r(i,k)+D_r(i+1,k),
       D_r(i,k+1)+D_r(i+1,k-1)).
At the outer offset K use the ordinary row-r box bound for k+1. This is valid for every allowed initial integer tape because every comparison is a shared-parent matched inequality. The one-offset bank recovers the two-stride envelope (the cross matching has a zero term). Larger banks contain at least as much information as smaller ones by induction and may give stronger bounds. Scalar upper at the next row is D_r(i,1). The method takes O(K N d) arithmetic operations through depth d on N sites, with O(K N) storage.

## Replays and archive connections

The quotient formula was checked for binary words through length 18, ternary through 11 and four colors through 9, using canonical child-pair IDs:

```js
for(let q of [2,3,4]){let codes=Int32Array.from({length:q},(_,i)=>i),nmax=q===2?18:q===3?11:9;for(let n=2;n<=nmax;n++){let M=q**n,H=M/q,D=new Map(),x=new Int32Array(M);for(let i=0;i<M;i++){let a=codes[Math.floor(i/q)],b=codes[i%H],k=Math.min(a,b)+","+Math.max(a,b);if(!D.has(k))D.set(k,D.size);x[i]=D.get(k);}codes=x;let expect=(M+q**Math.ceil(n/2))/2-(n%2?q*(q-1)/2:0);if(expect!==D.size)throw Error([q,n,D.size,expect]);}}
```

Three structural archive connections (not claims of equality of distinct models):
* [Circulant tournament reflection-reversal](https://github.com/eliottcassidy2000/math/blob/8ed2516c0ec6b55ed4c9adbc94c7a218b90c21c3/01-canon/theorems/THM-052-circulant-scalar-transfer.md) uses paired path reversal; its broader vertex-transitive claim was corrected in the archive. Here the exact reversal classification is proved for the overlapping fold.
* [Toda common-center Jordan profile](https://github.com/eliottcassidy2000/math/blob/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64/research/toda-multiarm-coxeter-jordan-profile-at-every-eigenvalue.md) compresses arms using named shared centers. The recurrence here matches shared children and assigns cost zero rather than treating the two occurrences as independent.
* [Mondrian ordered axis graphs](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) recover continuous coordinates from a finite incidence profile. The fold likewise keeps named incidence instead of scalar outputs, but only the present classification explains its exact two exceptional phases.

The tree classification and transport inequality hold for all tapes. Their prime-side contribution is a new robust finite bounding method; they do not guarantee infinite leading-wall renewal.
