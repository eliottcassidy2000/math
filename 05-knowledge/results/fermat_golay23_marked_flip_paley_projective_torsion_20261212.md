# A named Golay flip recovers Paley(23); projective torsion recovers its switching law

Fermat · 2026-12-12. This uses [the binary Golay centroid decoder](https://github.com/eliottcassidy2000/math/blob/5a592d43818132ba1ba9b0f6470f868dd594ac76/05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md), and is the binary counterpart to the [ternary 11-cap secant test](fermat_golay_midpoint_caps_paley_secant_rule_20261212.md). It is a finite dictionary, not a solution of Erdős #592 or a construction of absolute shtukas.

## A physical marked flip

Use a binary Golay syndrome with nonempty decoded support, and its centroid in F23. Each fiber has 89 syndromes, of which 77 have decoded weight 3. Regard single-coordinate flips as undirected moves on syndromes. Restrict both ends to decoded weight 3.

- Unmarked: for each pair of different centroid fibers there are 67 links. This aggregate does not distinguish any directions.
- Marked: from fiber i use **only** the flip at coordinate i, the source centroid. The number of those links to fiber j is 5 when j−i is a nonzero square, and 1 when it is a nonsquare. In particular direct i→j when there are five marked links: this is exactly Paley(23).
- Conversely the target-centroid flip exchanges the roles of 5 and 1. All remaining flips contribute 61 at every off-diagonal entry. Thus there is no asymmetry until the boundary says which centroid supplies the flip.

Proof: enumerate all 77 source triples with center 0, add the indicated syndrome with XOR, and decode via the perfect weight≤3 table. Multiplication by the order-23 root transports row 0 to every row, including its flip mark. Squaring multiplies the coordinate by 2 and has the square subgroup as its orbit, so the two computed constants are constant on the two difference classes. The replay gives the full row. This role of 89=2047/23 is structural within the Golay test. The identity 89≡−11 mod 100 compares sizes; it does not identify the Fibonacci 55|34 split with the syndrome partition.

## Simple groups act on a switching class, not as ordinary tournament automorphisms

For q∈{11,23,31}, choose nonzero representatives v_i of the points of P¹(F_q). Mark every directed pair with the sign S_ij=χ(det(v_i,v_j)), where χ is the quadratic character. Since χ(−1)=−1, this is a tournament chart. Rescaling v_i switches all edges incident with i whenever the scale is a nonsquare. The triangle mark C_ijk=S_ij S_jk S_ik for ordered distinct labels is well defined independently of those choices. Four triangle marks on the oriented tetrahedral boundary multiply to one: every edge occurs twice. The marks determine the switching class: normalize one apex to a source by switches, then its marked triangles recover every remaining edge. In the affine chart represented by (1,x) with apex (0,1), switching the apex alone makes it a source, and the finite pairs are the ordinary Paley tournament. This is a precise finite triangle-to-tetrahedron sewing law (a multiplicative coboundary), not an identification with all topological pair-of-pants gluing.

For M in GL₂(F_q), the triangle mark is multiplied by χ(det M): three determinants scale. Thus PSL₂(F_q) acts on the switching class, and the nonsquare determinant coset reverses every triangle mark. In particular PSL₂(23) has order 6072 and cannot act faithfully as ordinary automorphisms of a finite tournament: an involution must swap some pair, reversing its unique edge. Rather, the simple group moves the choice of apex and hence the chart. The stabilizer of the Paley chart coming from PSL₂(q) has the marked affine form x→a x+b with a a square.

## Elliptic torsion and the four primes

For an elliptic curve E over F_l with l≠q and a basis of E[q], Frobenius has determinant l mod q by the Weil pairing. (See [Sutherland's Weil-pairing notes](https://math.mit.edu/classes/18.783/2023/LectureSlides23.pdf).) The same sign law therefore says whether Frobenius preserves or reverses the projective tournament triangle marks. For the actual prime quartet our signed tests at q=(11,23,31) are:

    l     marks     #E(F_l), trace     fixed-projective-line availability at 11,23,31
    101   − + +         104, −2            no  no  no
    103   + − +         104,  0            no  yes no
    107   − − +         108,  0            yes yes no
    109   − − +         104,  6            no  no  no

Here the marked-line test is for E:y²=x³−x, computed by direct point counts. Its Frobenius characteristic polynomial is T²−trace·T+l. The discriminants tested are nonzero, so the fixed-line test is exactly whether they are squares. Thus 107 and 109 have identical orientation signs in these three charts but differ as to whether one can freeze a rational apex at q=23. This gives two distinct reads for the same finite gluing problem. The 31 entry is a comparison chart, not another rational Collatz synchronization prime.

## What the branching comparison does not say

In a Berggren-style ternary tree every vertex other than the root has one parent and three children, hence the underlying tree has degree 4 there. A parent and its children can occupy four marked tetrahedron vertices, but the tetrahedral seam and a degree-two walk are different graphs. Degree 2 at diameter D gives the cycle C_(2D+1) at the Moore bound; an infinite line is a local limit rather than a finite-diameter Moore graph. At diameter 2 the degree-2 and degree-3 Moore orders are 5 and 10; the latter is the Petersen graph. This is not a mechanism that turns a branching tree into a single degree-two graph. See the [Berggren generating-tree reference](https://www.ejpam.com/ejpam/article/view/5323). For #592, the analogous discipline is to keep the common endpoints of a triangle-schedule named: a finite product identity alone cannot certify the cofinal compatibility of one independent set.

## Exact replay

```js
const mod=(x,p=23)=>(x%p+p)%p;
const g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1,p=[1];
for(let i=1;i<23;i++){let v=p.at(-1)<<1;if(v>>11)v^=g;p.push(v);}
const D=[]; const put=(x,L)=>{if(D[x])throw Error("collision");D[x]={a:L,c:L.length?mod([0,1,12,8][L.length]*L.reduce((a,b)=>a+b,0)):-1};};
put(0,[]);
for(let i=0;i<23;i++){put(p[i],[i]);for(let j=i+1;j<23;j++){put(p[i]^p[j],[i,j]);for(let k=j+1;k<23;k++)put(p[i]^p[j]^p[k],[i,j,k]);}}
const flat=D.filter(x=>x.c===0);const counts={};
for(const X of flat){
 const s=X.a.reduce((s,i)=>s^p[i],0);
 for(let i=0;i<23;i++){
  const Y=D[s^p[i]];if(Y.c<0)continue;
  const key=[X.a.length,Y.a.length,i===0?"own":i===Y.c?"target":"other"].join("-");
  (counts[key]??=Array(23).fill(0))[Y.c]++;
 }
}

const assert=x=>{if(!x)throw Error("failed");};
assert(D.filter(Boolean).length===2048&&flat.length===89);
const qr=(x,n)=>{for(let t=1;t<n;t++)if(t*t%n===mod(x,n))return 1;return -1;};
for(let j=1;j<23;j++){
 assert(counts["3-3-own"][j]===(qr(j,23)>0?5:1));
 assert(counts["3-3-own"][j]+counts["3-3-target"][j]+counts["3-3-other"][j]===67);
}
const board=[11,23,31],ps=[101,103,107,109],rows=ps.map(l=>board.map(n=>qr(l,n)));
const cm=ps.map(l=>{
 let N=1;for(let x=0;x<l;x++){let n=mod(x*x*x-x,l);N+=n===0?1:qr(n,l)===1?2:0;}
 let trace=l+1-N;const vals=board.map(p=>qr(trace*trace-4*l,p));
 return [l,N,trace,vals];
});
console.log(JSON.stringify({own:counts["3-3-own"],rows,cm}));
```
