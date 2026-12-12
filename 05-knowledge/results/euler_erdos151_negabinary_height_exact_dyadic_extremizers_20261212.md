# Exact height range of the dyadic optimum: a negabinary word

Use [Cauchy's word dictionary](https://github.com/eliottcassidy2000/math/blob/df96f8a23fa05f57ebeb6a55c2d77ff0141987b8/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) and [Hadamard's largest-cube and aligned-slice results](https://github.com/eliottcassidy2000/math/blob/fc63e92750029dc6c80bbfa89d5e8006bda61c00/05-knowledge/results/hadamard_dyadic_optimal_palettes_three_maximum_cubes_20261212.md). This result is about the optimum palettes of this degree-growing circulant family.

Put m=2^r, n=3m. An optimum is a cyclic binary word w of length n, weight m, balanced on each cyclic dyadic window of length 2^j for j=0,...,r (counts floor or ceil of length/3). Write the positive positions as p_i in cyclic order, with p_(i+m)=p_i+n. Set gap height h_i=p_i-3i, periodic of period m. **Its range is exactly at most r. Exactly n named palettes attain range r, all translates of one word.** In contrast, the union of the three slices with one one in every aligned triplet is exactly height range <=2.

## Directed steps

Let D be the all-site height, D(x+1)-D(x)=3w_x-1, periodic by weight. At an even dyadic exponent its window increment is -1 or +2, at an odd exponent -2 or +1. Therefore *all* directed signed steps s_j=(-2)^j obey
`D(x+s_j)-D(x) in {-1,2}`.
Among all sites a minimum is reached immediately before a 1 and a maximum immediately after a 1 (other moves drop by one). Since D(p_i)=constant-h_i and D(p_i+1)=D(p_i)+2, range(D)=range(h)+2.

Every displacement modulo n has a unique address
`sum_(0<=j<r) epsilon_j (-2)^j + q (-2)^r, epsilon_j in {0,1}, q in {0,1,2}`.
Indeed the r low digits span a consecutive interval of m integers by induction (the two copies at each step are adjacent). The top digit then chooses one of the three cosets of this interval in the cyclic group. A path from a maximum of D to a minimum uses at most r+2 steps (the digit sum), dropping at most one per step. Hence range(D)<=r+2.

## Equality and existence

Equality forces the displacement from maximum to minimum to use all r low steps and the top step twice. All orders of traversal are legal, and every one of those steps must drop exactly one. Every address is a prefix of such an ordering, so if x0 is the chosen maximum, D at that address relative to D(x0) is exactly minus its digit sum. This proves uniqueness up to translation.

Conversely set D at each address to minus its digit sum. Adding a low s_j either changes a zero to a one, or changes a one to zero and borrows s_(j+1) since 2s_j=-s_(j+1). A borrow from a one finishes in total digit-sum change -2. A borrow at a zero replaces the pair (1,0) by (0,1) and propagates addition two sites farther, using -s_(j+1)=s_(j+1)+s_(j+2); the propagated pair is net zero. At the top, increment q modulo three changes the sum by +1 or -2, and a borrow at the top combined with the preceding 1→0 changes it by -2 or +1. Thus every directed step changes D by -1 or +2, including step 1. Reading w_x=(D(x+1)-D(x)+1)/3 gives a binary word; telescoping gives exactly m ones and the other signed steps certify all dyadic windows. This D has a unique maximum (only address of digit sum zero), so all n translations are distinct and they exhaust equality.

## The three aligned slices and the first genuinely unaligned words

There is an alignment if and only if the p_i fit the intervals [a+3i,a+3i+2], equivalently all h_i fit a length-two integer interval. Exactly max(0,3-range(h)) alignments are possible mod 3. At r<=2 all optima therefore lie in the union of the slices. For r>=3 the extremal word supplies explicit outsiders; they use a true carry in the signed coordinate, not a larger cube over any one alignment.

For r=0,...,4 one equality word starts respectively 001; 000101; 000100010101; 000100010001010100010101; 000100010001010100010001000101010001010100010101. The exact empirical histogram by gap range (not part of the proof) at r=1,2,3,4 is:
- r=1: 3, 6.
- r=2: 3, 42, 12.
- r=3: 3, 762, 684, 24.
- r=4: 3, 196602, 354252, 24360, 48.

The maximum is linear in the scale index even though the board is exponential, and extreme discrepancy forces a digit sum rather than a free choice of ternary alignment. It does not settle the full entropy or unrestricted #151.

```js

function maximal(r){
 const m=2**r,n=3*m, H=Array(n).fill(null);
 for(let mask=0;mask<m;mask++)for(let q=0;q<3;q++){
   let x=q*((-2)**r),t=q;
   for(let j=0;j<r;j++)if(mask>>j&1){x+=(-2)**j;t++;}
   const y=(x%n+n)%n;if(H[y]!==null)throw Error("duplicate address");
   H[y]=-t;
 }
 const w=H.map((x,i)=>(H[(i+1)%n]-x+1)/3);
 for(let j=0;j<=r;j++)for(let i=0;i<n;i++){
   const t=H[(i+((-2)**j)%n+n)%n]-H[i];
   if(t!==-1&&t!==2)throw Error([r,j,i,t]);
 }
 return {r,n,word:w.join(""),width:Math.max(...H)-Math.min(...H),weight:w.reduce((a,b)=>a+b,0)};
}

console.log(Array.from({length:9},(_,r)=>maximal(r)));
```
