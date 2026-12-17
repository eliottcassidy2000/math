# Fixed-support theta lifts require height linear in ternary precision

The [three named 16-edge supports](https://github.com/eliottcassidy2000/math/commit/2ee792a49cb5cbdf2c487f45527e0e2f0da0eab2) give rank six modulo 3^a and rank ten modulo 13^b for any finite requested precisions by CRT. The [reversal/height census](https://github.com/eliottcassidy2000/math/commit/b589e17f7e499cf958667c3f08b9255a00225d0c) prices small depths. The next lower bound is uniform in both depths and valid with any number of real arrow reversals.

Let H be the largest absolute entry of the full integer skew table. In the row for its support, let c₀,c₁,c₂ be the given coefficients. Then

`c₂ H² + c₁ H + c₀ ≥ 3^(2a)`.

In particular H/3^a has lower limit at least 1/√90, 1/√45, or 1/√60 respectively as a grows, independent of the 13-adic precision. For any fixed 13-adic depth, this matches the order of growth of the elementary balanced CRT upper bound.

| Route | ten vertices | original Pfaffian | c₀ | c₁ | c₂ |
|---|---|---:|---:|---:|---:|
| 4+2 | 2,3,4,5,6,7,8,9,10,12 | 45 | 510 | 345 | 90 |
| 5+1 | 1,3,4,5,6,7,8,9,10,11 | 45 | 570 | 330 | 45 |
| 6+0 | 0,1,3,4,5,7,8,10,11,12 | -45 | 480 | 405 | 60 |

**Proof.** Over Z/3^a, peel off the leading invertible six-by-six skew block. The zero Schur block gives a factorization of the alternating form as a rank-six block plus a block with every entry divisible by 3^a (do the congruence over the localized integers). A ten-row Pfaffian then needs at least two pairs from the latter block: at most three pairs can come from a rank-six alternating form. Equivalently the Pfaffian minors ideal is invariant under congruence, and every ten-row Pfaffian of the block diagonal has two factors of 3^a. This reasoning uses integral Pfaffian minors, not an exterior power divided by a nonunit factorial.

The ten vertices in the table have Pfaffian prime to 13 in the original signed matrix, so the integer Pfaffian remains nonzero for every admissible 13-adic lift. Its absolute value is therefore at least 3^(2a). On the other hand every perfect matching of the selected ten vertices uses at most two of the variable edges. Count matchings having zero, one, or two variable edges and bound their products by 1,H,H². This proves the inequality. The exponent comes from *both* sides: two residual skew pairs force the squared modulus, while only two freely weighted pairs fit in a matching on these ten vertices.

## Replay of the small certificates

```js
const Edges=[[[4,0],[0,9],[10,0],[0,11],[1,4],[6,1],[1,9],[11,1],[2,5],[2,10],[2,11],[4,11],[10,5],[12,6],[11,9],[9,12]],[[4,0],[0,8],[0,9],[10,0],[1,4],[6,1],[8,2],[2,10],[2,11],[6,4],[4,12],[12,6],[12,8],[11,9],[9,12],[12,10]],[[2,0],[4,0],[0,9],[10,0],[3,1],[1,4],[6,1],[2,9],[2,10],[2,11],[3,6],[6,4],[10,4],[12,6],[11,9],[9,12]]];
const tests=[[2,[2,3,4,5,6,7,8,9,10,12],45,[510,345,90,0,0,0]],[2,[1,3,4,5,6,7,8,9,10,11],45,[570,330,45,0,0,0]],[2,[0,1,3,4,5,7,8,10,11,12],-45,[480,405,60,0,0,0]]];
const a=(i,j)=>[1,3,7,8,9,11].includes((j-i+13)%13)?1:-1;
function pf(I){
 if(!I.length)return 1;
 return I.slice(1).reduce((v,j,k)=>v+(-1)**k*a(I[0],j)*pf(I.filter(i=>i!==I[0]&&i!==j)),0);
}
function weights(I,marked){
 if(!I.length)return [1,0,0,0,0,0];
 const C=[0,0,0,0,0,0];
 for(const j of I.slice(1)){
  const h=Number(marked.has(I[0]+","+j));
  weights(I.filter(i=>i!==I[0]&&i!==j),marked).forEach((x,k)=>{if(x)C[k+h]+=x;});
 }
 return C;
}
for(const [k,[deg,I,p,C]] of tests.entries()){
 const mark=new Set(Edges[k].map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(",")));
 if(deg!==2||p%13===0||pf(I)!==p||JSON.stringify(weights(I,mark))!==JSON.stringify(C))
  throw Error("certificate");
}
```

This is a height statement for the fixed weighted supports, not for the whole rank-six locus or the unmarked tournament problem. It supplies no lower bound growing with b when a is fixed.
