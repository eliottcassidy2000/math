# The next two small comparison masks in the Gilbreath carry tensor

[Ramanujan's mod-four chart](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md) identifies the possible active-comparison masks at time 2^k with the binary tensors on [3]^k having even sum on every coordinate line. It treats the apex as one named address of that tensor. The [higher-precision borrow chart](https://github.com/eliottcassidy2000/math/blob/ba64d643b8ee605fda96821810a4e35543d0acd5/research/gilbreath_dyadic_apex_fold_bits_by_kummer_borrows_20261214.md) instead counts potentially eligible coordinates before reading actual input parities. Here we classify the next two sparse **active** mod-4 masks, after the minimum boxes.

Write d=2^k. The first three distinct nonzero weights (as far as they exist) and their multiplicities are:

| Weight | Exists for | Total masks | Masks with odd apex |
| --- | --- | --- | --- |
| d | k≥1 | 3^k | d |
| 3d/2 | k≥2 | 6 binom(k,2) 3^(k−2) | d binom(k,2) |
| 7d/4 | k≥3 | 108 binom(k,3) 3^(k−3) | 7d binom(k,3) |

At time 16, these are weights **16, 24, 28**, of which **16, 96, 448** masks respectively have odd apex. These counts are of parity masks (two binary top tapes per mask), not of independent choices of the integer comparison signs.

## Shapes and proof

In a coordinate direction the three slices are U,V,U+V in the same code with one fewer dimension. If one slice is zero then the other two coincide, so that direction factors as a two-symbol choice and doubles weight. A minimum mask factors in all directions and is a two-symbol box, as in the cited chart.

If all slices are nonzero, each weighs at least d′=2^(k−1), so the weight is at least 3d′. Equality forces three minimum boxes. For two minimum boxes U,V, if their two-symbol choices differ in exactly h coordinates, the intersection has d′/2^h positions and the third slice weighs 2d′(1−2^−h). To have all slices minimum requires h=1. Thus the second shell factors on all but two coordinates; on those two it is a 6-cycle in the bipartite 3×3 board, equivalently the complement of a permutation matrix. Conversely any such factorization works. There are six choices on its two active coordinates and three choices on each passive coordinate. The decomposition is unique because only the two active coordinates use all three symbols in their supports.

For the third shell, if a direction has a zero slice, induction gives the same possibilities at doubled weights. Otherwise the slices either all have minimum weight (the second shell), or one slice has at least 3d′/2. Thus there is no weight strictly between 3d′ and 7d′/2. To equal 7d′/2 exactly two slices must be minimum and the third second-minimum. The two boxes must then differ in exactly two coordinates. This leaves three active coordinates altogether; on the 3×3×3 core, pick which slice has weight six (three choices), pick the first of the two ordered minimum 2×2 boxes (nine), and choose a different two-symbol pair along **both** its coordinates for the other box (four). The third slice is their XOR. The core uses all three symbols in every coordinate, so the active set is unique. Also the description can be counted using the first active axis in a fixed order: every slice along it is nonzero, and hence has the required 4,4,6 profile by the same weight bound. Therefore the core count is 3·9·4=108, with no repeated labeling from alternate slicing choices.

Finally coordinate-wise permutations of the three symbols make every address equivalent. In a shell of weight w, the fraction with a fixed named apex in the support is w/3^k by double counting. This gives the last column. It concerns the parity component of the wall and the next-bit comparison mask, not the position of the integer orange ancestors.

## Replay

```js
function tensor(k,x,origin=0){
 if(!k)return [x>>origin&1];
 const U=tensor(k-1,x,origin),V=tensor(k-1,x,origin+(1<<(k-1)));
 return [...U,...V,...U.map((u,i)=>u^V[i])];
}
function census(k){
 const H=new Map();
 for(let x=1;x<1<<(1<<k);x++){
  const a=tensor(k,x),w=a.reduce((z,v)=>z+v,0),p=H.get(w)??[0,0];
  p[0]++;p[1]+=a[0];H.set(w,p);
 }
 return [...H].sort((a,b)=>a[0]-b[0]).slice(0,3);
}
function check(){
 const B=(n,j)=>j>n?0:Array.from({length:j},(_,i)=>(n-i)/(i+1)).reduce((a,b)=>a*b,1);
 for(let k=1;k<=4;k++){
  const d=2**k,E=[[d,[3**k,d]]];
  if(k>=2)E.push([3*d/2,[6*B(k,2)*3**(k-2),d*B(k,2)]]);
  if(k>=3)E.push([7*d/4,[108*B(k,3)*3**(k-3),7*d*B(k,3)]]);
  if(JSON.stringify(census(k))!==JSON.stringify(E))throw Error("shell "+k);
 }
 return census(4);
}
console.log(check());
```

## Consequence on the actual anchored prime parity tape

At every coordinate take the **two symbols other than the apex symbol**. In the Lucas chart these choices fix all bits of n−r to 1, hence r=1, and let the spatial address vary freely. The resulting binary subcube is exactly the sequence of adjacent top-parity transitions (the first difference row). On an odd-apex mask, every passive two-symbol factor includes the apex symbol, therefore its intersection with this binary subcube fixes one of the two addresses. A mask in the minimum/second/third shell has respectively 0/2/3 active axes, so the transitions are contained in a binary face of dimension 0/2/3. Their number is odd (their XOR is the apex); therefore it is at most 1/3/7, respectively. This does not just bound a formal comparison count: it is a necessary feature of the actual top parity tape if one of the sparse cases occurs.

The first 17 actual odd-prime half-gaps are (1,1,2,1,2,1,2,3,1,3,2,1,2,3,3,1,3). They already contain ten parity transitions. Hence **any odd Gilbreath wall cell at a dyadic depth at least 16 misses all three sparse shells**. This is an unconditional comparison-mask restriction on the actual prime tape, but it does not distinguish an odd apex of height 1 from 3 or more.
