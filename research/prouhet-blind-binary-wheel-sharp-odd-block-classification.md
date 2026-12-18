# Every shortest blind binary wheel sampler is an odd-block law

In the [blind Prouhet wheel model](https://github.com/eliottcassidy2000/math/blob/337a419b1407e25f33f996ba584646dbd220185a/research/littlewood-prouhet-blind-erasure-exact-binary-wheel.md), let n switch groups contribute bits and allow any subset of at most e<n groups to be erased. Fixed offsets never affect fairness. For n mobile groups, exactly **2^(e+1)** boards are necessary and sufficient. This generalizes the case e=n−2. The same budget applies with one immobile group if e≤n−2: pin that group, pin n−e−2 others, and take all e+1 free bits. If all but one group can be erased, an immobile group makes the requirement impossible.

The equality cases have an explicit classification, valid even for arbitrary nonnegative board probabilities. Put d=n−e−1. Pin some coordinates; partition some of the others into disjoint odd blocks of size at least three. Within each block the coordinates all equal one fair latent bit up to fixed complements. Singleton unpinned coordinates each get their own fair bit. All latent bits are independent. The number of pins plus the sum of |block|−1 must equal d. These and only these laws attain the support minimum. If a physical group is immobile it must, of course, be one of the prescribed pins. The board list at minimum uses each support point with the same probability.

The relationship to [minimum binary trades](https://arxiv.org/abs/1810.02296) is that multiplying a real cube function by the full parity character reverses its Fourier degrees; the resulting signed function has vanishing low-degree marginals. We give a direct proof in the nonnegative sampler formulation.

## Support bound and equality

Fairness for all survivors is equivalent to zero Walsh coefficients at all weights at least n−e; a sampling density f therefore has Walsh degree at most d. Any nonzero degree-d real cube function has support at least 2^(n−d). Induct on n: splitting on a coordinate gives two slices of degree at most d; if one is zero the other has degree at most d−1, and if both are nonzero add their bounds. The edge cases d=0 and d=n are immediate. A coordinate-pinned subcube attains the bound.

For the equality case, below is the linear-code observation that makes the same induction rigid. For an affine support x+U of codimension d, the uniform law has Fourier support W=U^perp (all coefficients on W have equal absolute value). Thus degree at most d means every element of this d-dimensional binary subspace W has Hamming weight ≤d. Put a generator matrix into the systematic form [I|M] by choosing pivot coordinates. The sum of all rows has d pivot ones, so its tail is zero. The sum omitting row i has d−1 pivot ones; its tail equals row i's tail and has weight at most one. Each nonzero tail column consequently uses an even number of rows, and different such columns use disjoint row sets. The zero-tail rows pin individual coordinates. Each nonzero tail column, together with its even number of pivot rows, gives exactly an odd block. Unused columns are free.

In addition, W can be recovered from its weight-d vectors alone: the sum of all rows v has weight d; for each nonzero-tail row r_i, v+r_i has weight d, so r_i belongs to the span of the weight-d vectors. The coordinates present in every weight-d vector are precisely the zero-tail pivot rows. Indeed, omitting any such row decreases weight by one and its removal cannot be compensated: if j rows are omitted, weight is d−j plus at most the number of nonzero-tail omissions. Conversely each nonzero-tail pivot is absent from the vector v+r_i, and every tail coordinate is absent from v. Adjoin the singletons on the intersection of all top supports to recover W.

Now induct on the minimum-support **nonnegative** f. If one slice vanishes, the other has degree d−1 with minimum support, and the new coordinate is pinned. If both slices survive, both attain the support bound at degree d in dimension n−1. They are positive constants times affine-coset indicators by induction. Their two degree-d parts agree because the difference of the slices has degree at most d−1. The top supports therefore reconstruct the same W by the observation above; the nonzero coefficients in the common top imply identical positive masses on the two cosets. Two parallel cosets in distinct slices together form one affine coset, carrying uniform probability. Apply the systematic form to its annihilator to conclude the classification.

## Five-switch check

With n=5, e=2, d=2, the optimum is eight boards. There are 40 supports with two pins and 40 with one tied triple and no pins, so the optimum does not require *any* deterministic group when all five can move. An exhaustive independent 32-choose-8 census checks every parity of size 3, 4, or 5:
```js
function census(){
const n=5,k=8, checks=[];
for(let a=0;a<32;a++){let b=a,w=0;while(b){b&=b-1;w++}if(w<3)continue;let M=0;for(let x=0;x<32;x++){let b=a&x,p=0;while(b){b&=b-1;p^=1}if(p)M|=1<<x;}checks.push(M);}
const pc=v=>{v-=((v>>>1)&0x55555555);v=(v&0x33333333)+((v>>>2)&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
let all=0,bin={};
function go(j,t,S){if(t){for(let x=j;x<=32-t;x++)go(x+1,t-1,S|1<<x);return;}
 if(checks.some(M=>pc(M&S)!==4))return;
 let fixed=0;for(let i=0;i<n;i++){let m=0;for(let x=0;x<32;x++)if((x>>i)&1)m|=1<<x;let c=pc(m&S);if(c===0||c===k)fixed++;}
 all++;bin[fixed]=(bin[fixed]||0)+1;
}
go(0,k,0);return {all,bin};}
const {all,bin}=census();
if(all!==80||bin[0]!==40||bin[2]!==40)throw Error("blind sampler census");
```

This is a statement about the first binary digit and exact synthetic lists. It does not control the distribution after primality is imposed, does not treat higher digits as independent, and does not change the mark bound for recovering the radix gcd.
