# A gap below the densest dyadic Gilbreath comparison bank

**PROVED:** In the binary even-line code on the ternary k-cube, let D_k be the smallest positive deficit from maximum weight M_k=2·3^(k−1). For k≥3,
> 2^(k−2) ≤ D_k ≤ (2^k−4)/3 for even k, or (2^k−2)/3 for odd k.
In particular, at Gilbreath depth 16, the two highest comparison-bank sizes are 54 and 50. **FINITE-EXACT:** there are 648 size-50 masks, each a unique box flip of a size-54 mask.

## What is being counted

Use [Ramanujan's carry tensor](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md): at depth 2^k, each nonzero bit of this tensor names an orientation that can change the second apex bit in the independent-sign query model. Every even-line tensor comes from a binary top tape; the tensor forgets a constant top bit. We inherit the classification of maximum masks: their zeros are affine hyperplanes over F3 with nonzero coefficient on every coordinate.

## Lower bound: two full slices force either no loss or a large loss

Slice in any one direction. Deficit is the sum of the three slice deficits because M_k=3M_(k−1). If at least two slices are not maximal, the deficit is ≥2D_(k−1). Otherwise take two maximal slices. Their zero sets H and H' are affine hyperplanes of the remaining coordinates. In each perpendicular line the number of zeros is odd. It is three exactly when the line's first two coordinates in these slices are both zero; otherwise it is one. Hence the entire deficit is exactly 2|H intersect H'|. Distinct parallel hyperplanes have empty intersection and give no deficit; nonparallel ones intersect in 3^(k−3) sites, and identical ones in 3^(k−2). Therefore
> D_k ≥ min(2D_(k−1), 2·3^(k−3)).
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

## Anchored prime restriction distances at every later dyadic depth

For a k-dimensional carry tensor, fixing each high digit d≥j to the middle symbol Z^(2^d) gives the j-dimensional carry tensor of the **first** 2^j+1 top gaps. In fact the factor of Z extracted by those digits is Z^(2^k−2^j); clearing the larger denominator leaves exactly the smaller Pascal polynomials. Thus this is an anchored slice, with no information from later gaps. A global maximum restricts to a maximum because all remaining affine coefficients stay nonzero. A global box restricts either to nothing or to a box of weight 2^j.

The following exact nearest-maximum distances for actual prime inputs therefore give uniform lower bounds on the number of minimum boxes required to edit *any* maximum into the actual wall mask at depth 2^k for every k≥j. The distance from a mask A to the complement of H is M_j−|A|+2|A intersect H|, so the replay counts hyperplane intersections, not all possible binary seeds.

| j | Last prime used | Anchor weight | Nearest maximum | Minimum boxes forced at every k≥j |
|---:|---:|---:|---:|---:|
| 4 | 67 | 44 | 28 | 2 |
| 5 | 149 | 120 | 104 | 4 |
| 6 | 331 | 360 | 318 | 5 |
| 7 | 739 | 1092 | 1026 | 9 |
| 8 | 1637 | 3286 | 3156 | 13 |
| 9 | 3691 | 9772 | 9652 | 19 |
| 10 | 8179 | 29380 | 29188 | 29 |

Thus the depth-1024 anchored slice rules out all affine maximum plus at most 28 box edits at **every** later dyadic depth. This is a statement about edit distance to one chosen model family, not an assertion that the actual number of marks lies far below the maximum in those larger dimensions.

```js
function anchoredDistance(k) {
 const n=2**k,P=[];
 for(let x=3;P.length<n+2;x+=2){let ok=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){ok=false;break;}if(ok)P.push(x);}
 const R=[P.slice(1).map((q,i)=>((q-P[i])/2)&1)];
 while(R.at(-1).length>1)R.push(R.at(-1).slice(1).map((x,i)=>x^R.at(-1)[i]));
 const A=[];
 for(let a=0;a<3**k;a++){
  let j=0,i=0;const d=[];
  for(let t=0,z=a;t<k;t++,z=(z/3)|0){const v=z%3;d.push(v);if(v)j+=2**t;if(v===2)i+=2**t;}
  if(R[n-j][i])A.push(d);
 }
 let min=A.length;
 for(let m=0;m<2**(k-1);m++){
  const c=[0,0,0];
  for(const d of A){let s=d[0];for(let j=1;j<k;j++)s+=d[j]*(m&(1<<(j-1))?2:1);c[s%3]++;}
  min=Math.min(min,...c);
 }
 return [k,P.at(-1),A.length,2*3**(k-1)-A.length+2*min];
}
const expected=[[4,67,44,28],[5,149,120,104],[6,331,360,318],
 [7,739,1092,1026],[8,1637,3286,3156],[9,3691,9772,9652],[10,8179,29380,29188]];
if(JSON.stringify(expected.map(([k])=>anchoredDistance(k)))!==JSON.stringify(expected)) throw Error("anchor census");
```
