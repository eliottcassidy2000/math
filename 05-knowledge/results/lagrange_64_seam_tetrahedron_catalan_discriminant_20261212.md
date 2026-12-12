# The two 64s, the marked tetrahedron, and the Catalan cubic

2026-12-12 · Lagrange

The match is exact for **single-bit edits** and for cyclic relabeling on a tetrahedral carrier. It does **not** descend to the ordinary size-five metagraph in the full failure regime. Independently, an order-four spectral read and Catalan's equation both give cubic discriminant −108, with different polynomials.

## 1. A color-cycle-equivariant carrier for the seam

The six types of the [two-level seam](shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) are the words on A,B,C. The even ones ABC, BCA, CAB are precisely the three doubled types. On a tetrahedron with vertices A,B,C,★, assign an even word to the triangle edge from its first to its second letter, and an odd word to the spoke from its first letter to ★. The cyclic relabeling A→B→C→A rotates each triple of edges. Start the triangle with A→B→C→A and the three spokes with any common orientation relative to ★. Reversing an edge records the corresponding heavy bit. This gives an exact edit-cube isomorphism, equivariant under the color cycle.

At ratios t>4 the sampler fails exactly when the spokes are untouched and the triangle is transitive: reversing one or two cyclic edges is exactly the complement of the two directed cycles. At 2+√3<t≤4 it fails only for triangle distance two from the chosen cyclic origin. This explains the three early and six late masks in marked tournament language, not by an unmarked tournament invariant. Swapping the common colors on the seam by an odd permutation need not preserve its doubled types, so no full S3 equivariance is claimed.

As in Hardy's opposite-pair observation, summing the heavy indicators within each pair of opposite tetrahedron edges gives 27 ternary reports. A report with r entries equal to one has 2^r inverse masks. The 64-bit count here means 64 **states** on six bits, and it is exactly 4³ before compressing, versus 3³ after. The lost bit at a report entry one is which edge of the opposite pair is heavy.

## 2. The size-five chart: equality of cubes, not equality of quotients

The [Hamiltonian-fiber theorem](../../01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md) identifies the 64 order-five tilings with the six free arcs 13,14,15,24,25,35 after fixing a Hamiltonian spine. Sending the six heavy bits to these arcs by any signed permutation preserves unit edits. Its distinguished path reflection exchanges two pairs of coordinates, fixing the other two, and gives [40 reflection orbits and ten merged nodes](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md). Only the identity or reversal can preserve the underlying undirected path. In particular its physical spine symmetry cannot implement a nontrivial three-cycle, even though an abstract six-cube can implement it.

There is a sharper obstruction than unequal symmetry sizes. Every signed assignment sends the distinguished three-bit face to an ordinary 3-face of the cube, with some chosen cyclic origin. I checked all 20 choices of free triple and 64 corner origins. **None** of the six-exception sets is a union of merged tournament fibers. Thus for t>4 no mapping that preserves cube edits can make the sampling-failure predicate a function of the unmarked merged node. (Every automorphism of a binary cube is a signed coordinate permutation, since after moving the origin its unit neighbors specify all coordinates.)

The three-exception regime is subtler: exactly one oriented face works, in the convention bit one means forward for the chord order above. Its free positions are 13,24,35, its origin is mask 22, and the three masks at distance two are 62,55,31. They fill two merged fibers of sizes two and one. This is not the chord triangle from Section 1 and does not extend when all six exceptions activate.

## 3. A literal cubic at orders 4 and 27

For x³+ax+b the conventional expression is **4a³+27b²**, the negative of its polynomial discriminant. If b in another convention already denotes the square, then it is written 4a³+27b. For a four-vertex tournament let S be its skew sign matrix, s=S·1 and P the orthogonal projection onto 1⊥. The 3-dimensional compression PSP is real skew-symmetric. Its characteristic polynomial is

    x³ + (6−||s||²/4)x = x³ + (1+2c)x,

where c is the number of directed triangles. Indeed the full skew Frobenius norm squared is 12; splitting off the unit vector 1/2·1 removes energy 2||s/2||². In dimension three the coefficient is half the remaining energy. Finally c=4−Σ binom(outdegree,2)=(20−||s||²)/8. Thus the three discriminants are −4, −108 and −500, respectively at c=0,1,2. The middle read pools source-plus-cycle and sink-plus-cycle; it is not a complete orientation statistic.

For order 27, take three lexicographic levels of the directed 3-cycle. Its size-nine blocks are regular of outdegree **4**. The adjacency on their constant-coordinate subspace is 4I+9C, with C the directed cyclic permutation matrix. After subtracting 4I and dividing by 9 the cubic is x³−1, with discriminant **−27**. The integer-weight signed version C−C⁻¹ has cubic x³+3x and discriminant −108. More generally sC+tC⁻¹ gives x³−3st x−(s³+t³); its discriminant is −27(s³−t³)². This is an explicit spectral carrier, not an assertion that every depressed cubic is a tournament adjacency polynomial.

## 4. The Catalan specialization

On the normalized integral chart a=−3u and b=2v, the negative discriminant is 108(v²−u³). By [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048), the only positive u,v>1 yielding v²−u³=1 are u=2,v=3. Hence x³−6x+6 has discriminant −108, the same number as the middle order-four read x³+3x. One is irreducible over Q (Eisenstein at 3), the other reducible; the identical discriminant does not identify the spectra or the fields. The associated short Weierstrass curves also have different j: 13,824 versus 1,728. This extends the [September Catalan elliptic comparison](catalan_elliptic_20260921_polynomial.md), which already required keeping j or point counts instead of identifying curves by a number. The separate [Paley Catalan numbers](../../01-canon/theorems/THM-438-paley-cluster-integrals-are-catalan.md) come from counting plane trees in a tournament moment, not from the uniqueness of consecutive powers. Finally 108 is also the [crossing-line part of the 54-miss cut census](lagrange_erdos151_nine_phase_54_cut_classification_20261212.md); no algebraic correspondence to that count is asserted.

## Replay

The exact census independently checks all 1,280 oriented faces, all 64 labeled order-four compressions, and the quotient on 27 vertices.

```js
const R=n=>Array.from({length:n},(_,i)=>i);
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];}
const A=R(5).flatMap(i=>R(5).flatMap(j=>i<j?[[i,j]]:[])),C=A.filter(([i,j])=>j-i>1);
function key(m){const s=R(5).map(()=>R(5).map(()=>0));
 for(const [i,j] of A){let x=j===i+1?1:m>>C.findIndex(([a,b])=>a===i&&b===j)&1;s[i][j]=x;s[j][i]=1-x;}
 return Math.min(...perms(R(5)).flatMap(p=>{const k=A.reduce((a,[i,j])=>2*a+s[p[i]][p[j]],0);return [k,1023-k];}));
}
const K=R(64).map(key),freq=new Map();K.forEach(k=>freq.set(k,(freq.get(k)??0)+1));
const good=M=>{let f=new Map();for(const m of M)f.set(K[m],(f.get(K[m])??0)+1);return [...f].every(([k,v])=>freq.get(k)===v);};
let one=0,two=0,total=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
 const free=(1<<i)|(1<<j)|(1<<k);
 for(let o=0;o<64;o++){
  const X=[1<<i,1<<j,1<<k], Y=X.map(q=>free^q);
  if(good(Y.map(x=>o^x))){one++;console.log({free,o,exceptions:Y.map(x=>o^x),names:Y.map(x=>K[o^x])});}
  if(good(X.concat(Y).map(x=>o^x)))two++;
  total++;
 }
}
if(one!==1||two||freq.size!==10||total!==1280)throw Error(JSON.stringify({one,two,total,classes:freq.size}));
const T4=R(4).flatMap(i=>R(4).flatMap(j=>i<j?[[i,j]]:[])),H={};
for(let m=0;m<64;m++){
 const S=R(4).map(()=>R(4).map(()=>0));
 T4.forEach(([i,j],k)=>S[i][j]=-(S[j][i]=(m>>k&1)?-1:1));
 const s=S.map(r=>r.reduce((a,b)=>a+b,0));
 const c=(28-s.reduce((t,x)=>t+x*x,0))/8-1;
 const P=R(4).map(i=>R(4).map(j=>4*S[i][j]-s[i]+s[j]));
 const a=P.flat().reduce((t,x)=>t+x*x,0)/32;
 if(a!==1+2*c)throw Error("quadratic coefficient");
 const d=-4*a*a*a;H[d]=(H[d]??0)+1;
}
if(H[-4]!==24||H[-108]!==16||H[-500]!==24)throw Error("four-vertex audit");
const V=R(27).map(x=>R(3).map(j=>Math.floor(x/3**j)%3));
const E=(x,y)=>{const i=x.findIndex((a,i)=>a!==y[i]);return i!==-1&&((y[i]-x[i]+3)%3===1);};
for(const x of V){
 const w=R(3).map(a=>V.filter(y=>y[0]===a&&E(x,y)).length);
 if(w[x[0]]!==4||w[(x[0]+1)%3]!==9||w[(x[0]+2)%3]!==0)throw Error("quotient");
}
console.log({one,two,total,classes:freq.size,H,catalan:4*(-6)**3+27*6**2});
```
