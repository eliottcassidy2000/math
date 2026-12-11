# Seven and eight are the exact seam thresholds for the 3/4 carry family

**PROVED for three equal-size children from the typed triangle–tetrahedron carry family.** Place them around a directed triangle, then reverse the outer triangle only. If two child words coincide the two boards are isomorphic. If all three are distinct, the first directed induced motif discrepancy is exactly at **7** vertices, and the first strongly connected one at **8**. The two differences have the same signed determinant. The new step is that the child (triangle, tetrahedron) points are *never collinear* in this family. Arbitrary children need not obey any uniform threshold.

## The two secant bands

Write x=C/n³ for cyclic triangles and y=(Q+3C/2)/n⁴ for the corrected strong-four count from the [equal-child carry](ramanujan_triangle_tetrahedron_fractal_carry_signature_20261211.md). Starting at (0,0), the two outer maps are

    3: (x,y) ↦ (1/27+x/9,  1/54+y/27),
    4: (x,y) ↦ (1/32+x/16, 1/64+y/64).

Coordinates of nonempty words lie in [1/32,1/24] × [1/64,1/52]. For any pair of equal-length words with different first digits, the 3 point has larger x and y. At length one the secant slope is 1/2. At length at least two, put the nonempty tail bounds separately into the two affine maps. In particular

    1/27 + 1/(9·32) − 1/32 − 1/(16·24) ≤ Δx
      ≤ 1/27 + 1/(9·24) − 1/32 − 1/16²,
    1/54 + 1/(27·64) − 1/64 − 1/(64·52) ≤ Δy
      ≤ 1/54 + 1/(27·52) − 1/64 − 1/64².

Dividing the lower y bound by the upper x bound gives more than 1/3; dividing the upper y bound by the lower x bound gives less than 3/5. For any equal-length distinct pair, strip its common prefix: each stripped digit k divides the slope by k in the original coordinates. Thus all secants are positive and below 3/5. In a triple strip its common prefix. The two points in the majority first-digit branch have slope less than (3/5)/3=1/5, while either cross-branch slope is greater than 1/3. No collinearity. In ascending x order, the determinant of rows (1,x,y) is positive when the majority branch is 4 and negative when it is 3, at that first three-way split.

Equal vertex order implies equal counts of digits 3 and 4 by unique factorization and hence equal length. For these children replacing (x,y) by (C,Q) is an invertible orientation-preserving affine linear map. In fact det(1,C,Q)=n⁷ det(1,x,y) with rows formed in the same child order. This is an exact nonzero signed integer.

## What the nonzero determinant reads

Use the [existing cyclic seam determinant filter](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560): for a motif F let v_F be the vector of its counts in the three children. The reversal alternates assignments to two blocks by det(1,v_F,v_G), and to three by det(v_F,v_G,v_H), up to orientation convention. These contributions can be grouped by motif, so vanishing for each block assignment type suffices. At orders one and two all v are constant because child sizes agree; at order three all lie in span(1,C), since there are only cyclic and transitive triples.

- **Ordinary first difference, order 7.** Up to order six every two-block split has a constant factor, except 3+3 with both vectors in span(1,C). Every three-block split up to order seven has two constant factors. Take the ordered join C3→S4 on seven vertices. Its two strongly connected components fix the two-block split and a three-block split cannot contribute because it would be strong. Single-child occurrences cancel. The difference is det(1,C,Q) up to a fixed sign.
- **Strong first difference, order 8.** No two-block split is strong. At order eight use the cyclic triangle with children C3, S4 and a singleton, in that cyclic order. Its three maximal proper modules are exactly its three blocks: a module meeting two blocks must meet the third (a vertex in the third sees the first two in opposite directions), and a module meeting all three can omit no vertex for the same reason. Any proper module is therefore contained in one original block. The three child sizes differ, so no other three-block split of this motif can change the sign or cancel its contribution. The difference is the same determinant, up to sign.
- If two child words agree, exchanging their blocks and keeping the third gives an isomorphism between the reversed outer skeletons.

These are unlabelled directed motif counts. Merging types with their converses kills the test: every seed is self-converse and so is each uniform recursive child (inductively reverse and relabel the skeleton and each child). The two outer seam boards are then each other's converse. The path-cover run-reversal invariance is consistent with these first differences and is not a reconstruction statement. The unrestricted commutator/word-subsequence towers delay general motif discrepancies by leaving the typed child family; they do not contradict a constant threshold here.

## Sources, typed meaning and replay

[October S68](../../00-navigation/S68.md) had equal triangle counts in two actual composition fibres at n=36; it is a warning against extending this restricted result to arbitrary same-size children. The [December f/g splice chart](f_g_tournament_platonic_three_to_five_20261208.md) preserves a mixed record plus a retained address. In this particular realization the two dilations from the corrected count preserve enough relative scale to make secant slopes distinguish within-branch from cross-branch triples. This is not a replacement definition of the owner's f or g. Reread [Hutchinson §5.2(3), especially the first-divergence proof of (iv)](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf#page=19), cited in the carry note: separating cylinders alone separates points, not secants. The quantitative two-band bound is the extra ingredient here. The new question outside this family is whether a small additional marked physical observable can still read the seam when all low-order motifs and path-cover totals agree.

Exact replay: 135,044 distinct equal-order triples through depth eight, including the sign and the 128,304 example in the separate seam calculation.

~~~js
function params(w){
 let n=1n,C=0n,Q=0n;
 for(const a of [...w].reverse()){
  const k=BigInt(a),T=k-2n,U=k-3n;
  [C,Q]=[k*C+T*n**3n,k*Q+3n*T*n**3n*(n-1n)/2n+U*n**4n];
  n*=k;
 }
 return [C,Q];
}
function det([a,b],[c,d],[e,f]){return (c-a)*(f-b)-(e-a)*(d-b);}
let words=[""],checks=0;
for(let n=1;n<=8;n++){
 words=words.flatMap(w=>[w+"4",w+"3"]);
 const banks=new Map();
 for(const w of words){
  const k=w.split("3").length-1,v=params(w);
  if(!banks.has(k))banks.set(k,[]);
  banks.get(k).push([w,v]);
 }
 for(const bank of banks.values()) for(let i=0;i<bank.length;i++)
  for(let j=i+1;j<bank.length;j++) for(let k=j+1;k<bank.length;k++){
   const [a,A]=bank[i],[b,B]=bank[j],[c,C]=bank[k];
   let p=0;while(a[p]===c[p])p++;
   const sign=b[p]==="4"?1n:-1n;
   if(det(A,B,C)*sign<=0n)throw Error([a,b,c].join());
   checks++;
  }
}
if(det(...["433","343","334"].map(params))!==-128304n)throw Error("witness");
console.log(checks);
~~~
