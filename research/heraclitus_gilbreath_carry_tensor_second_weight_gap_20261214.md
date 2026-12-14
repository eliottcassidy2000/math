# A gap below the densest dyadic Gilbreath comparison bank

**PROVED:** In the binary even-line code on the ternary k-cube, let D_k be the smallest positive deficit from maximum weight M_k=2·3^(k−1). For k≥3,
[
2^{k-2}le D_kle
\begin{cases}(2^k-4)/3&k\text{ even},\\
(2^k-2)/3&k\text{ odd}.
\end{cases}
]
In particular, at Gilbreath depth 16, the two highest comparison-bank sizes are 54 and 50. **FINITE-EXACT:** there are 648 size-50 masks, each a unique box flip of a size-54 mask.

## What is being counted

Use [Ramanujan's carry tensor](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md): at depth 2^k, each nonzero bit of this tensor names an orientation that can change the second apex bit in the independent-sign query model. Every even-line tensor comes from a binary top tape; the tensor forgets a constant top bit. We inherit the classification of maximum masks: their zeros are affine hyperplanes over F3 with nonzero coefficient on every coordinate.

## Lower bound: two full slices force either no loss or a large loss

Slice in any one direction. Deficit is the sum of the three slice deficits because M_k=3M_(k−1). If at least two slices are not maximal, the deficit is ≥2D_(k−1). Otherwise take two maximal slices. Their zero sets H and H' are affine hyperplanes of the remaining coordinates. In each perpendicular line the number of zeros is odd. It is three exactly when the line's first two coordinates in these slices are both zero; otherwise it is one. Hence the entire deficit is exactly 2|H intersect H'|. Distinct parallel hyperplanes have empty intersection and give no deficit; nonparallel ones intersect in 3^(k−3) sites, and identical ones in 3^(k−2). Therefore
[
D_kge\min(2D_{k-1},2\cdot3^{k-3}).
]
At k=3, positive deficit is at least 2 by even parity (and the box construction below attains it). Induct.

## Upper bound: flip a marked box

Start with a maximum mask; rescale the coordinates so its zero set is sum x_i=c. Flip the k-fold box {0,1}^k: its indicator belongs to the code and the loss is 2^k−2Z, with Z box points on the hyperplane. The roots-of-unity filter gives Z=(2^k+2 cos((k−2c)π/3))/3. Pick c so the cosine is 1 for even k and 1/2 for odd k. This produces the stated positive losses.

A translation of the ternary cube can place the fixed apex address on a 0 or a 1 of any mask of either highest weight, so the same extrema apply with either prescribed apex parity. This does not force that parity profile to occur on any specified prime cone.

At k=4 there are 24 maximum masks. For each, after rescaling, the 81 boxes are translates of {0,1}^4 and exactly 27 have the maximizing sum offset modulo 3. Distinct maximum masks differ in at least 36 sites, since their zero hyperplanes have size 27 and intersect in at most 9. A box changes 16 sites, so a size-50 mask from this construction has a unique maximum parent and then a unique box. The 24·27=648 outputs exhaust the 648 codewords of weight 50 in the enumeration below. The second-weight formula is proved without enumeration at k=4; exhaustiveness of the box classification there is finite-exact.

## Replay

The first two address symbols supply a binary tensor basis. Read the third as the sum of the two to generate each of the 2^(2^k) tensors exactly once. Over the checked range k≤4 the integer bitset masks fit JavaScript bit operations.

```js
function census(k) {
 const N=2**k, A=3**k, masks=Array.from({length:A},(_,j)=>{
   let t=j,u=1;for(let a=0;a<k;a++,t=Math.floor(t/3)){const v=t%3;if(v===1)u<<=2**a;else if(v===2)u^=u<<2**a;}return u;});
 const out=new Map;
 for(let x=0;x<2**N;x++){
  let w=0;for(const m of masks){let v=x&m,p=0;while(v){p^=1;v&=v-1;}w+=p;}
  out.set(w,(out.get(w)||0)+1);
 }
 return [...out].sort((a,b)=>b[0]-a[0]);
}
const head=k=>JSON.stringify(census(k).slice(0,2));
if(head(3)!=="[[18,12],[16,54]]" || head(4)!=="[[54,24],[50,648]]") throw Error("census");
```

## Scope

Even a completely resolved second bit cannot rule out height shifts by four. This strengthens only the finite mark-count side of the [ordered quotient budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md); the anchored height-five route remains an integer comparison problem. The distinction is the same as in the [2-adic Frobenius / positive join budget](https://github.com/eliottcassidy2000/math/blob/9a2d266f790c13e653857abdc95b8fdf89833cb7/research/heraclitus_rule90_chanpak_frobenius_positive_lift_barrier_20261214.md): knowing the support of a local residue functional is not a bounded realization over the positive tournament-count semiring or a global gluing theorem.
