# The next two weights of the full tournament four-cycle code

December 12, 2026. [Kaczynski's full quartic code](https://github.com/eliottcassidy2000/math/commit/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6) has minimum nonzero weight `(n−2)(n−3)`, attained by a single changed arc. The next two weights also have concrete arc witnesses:

| Weight rank | Exact weight | Representatives |
|---:|---:|---|
| 1 | (n−2)(n−3) | one changed arc |
| 2 | 2(n−3)² | two adjacent changed arcs |
| 3 | 2(n−2)(n−3)−4 | two disjoint changed arcs |

For n≥9 all three values and characterizations hold modulo switching and global reversal. The second weight and its characterization already hold for n≥7. For n=7,8 direct quotient enumeration also gives the displayed third weight and the multiplicity of the disjoint-edge representatives. As in the minimum-distance result, weights count unoriented simple four-cycle signs that differ, not rounded-trace errors.

## Patch two low-weight deletion charts

A sign ratio is a ±1 label on each undirected edge; switching and reversal change representatives but do not change four-cycle products. Choose a root and switch its ratio star to all positive. A representative with exceptional edges avoiding the root then has at most that many exceptional leaf edges after normalization, against a single background leaf sign (which can be reversed).

Suppose the u- and v-deletions each have representatives with a few exceptional edges. Choose a common root outside u,v and outside the endpoints of those two exceptional supports. Their normalized backgrounds must agree if the overlap has more edges than the total exceptional budget: any shared edge outside both exceptional sets reads both backgrounds. Then the whole original sign ratio is represented by the union of the two exceptional sets and at most the extra edge uv. This is the sparse-support extension of the published two-trivial-deletion lemma. In particular, a ratio not equivalent to a single edge has at most one trivial deletion.

Write `L_n=(n−2)(n−3)`, the number of four-cycles through a fixed edge. Two adjacent edges share n−3 such cycles; two disjoint edges share exactly two. Thus their parity weights are respectively `B_n=2(n−3)²` and `C_n=2L_n−4`. For a support of s≤5 exceptional edges, the parity union bound
```
weight ≥ s L_n − 2 ∑_(edge pairs) (# common cycles)
       ≥ s(n−3)(n−s−1)
```
holds for n≥5: a cycle hit j times contributes at least j−2 binom(j,2) to parity. For n≥7 and s=3 this lower bound strictly exceeds B_n. For n≥9 and s=3,4,5 it strictly exceeds C_n.

## Second weight by induction

The n=6 value is 18 by exact enumeration below, as required for B_6. Take n≥7 and a ratio not equivalent to one edge. If two deletions have first weight, they each have a one-edge representative. A common safe root exists (at most six vertices excluded), and patching gives at most three exceptional edges. The arc counts above show weight at least B_n, with equality only for adjacent edges.

Otherwise at most one deletion has first weight, and at most one is trivial. Each changed four-cycle survives exactly n−4 deletions. Thus the induction bound is
```
[(n−2) B_(n−1) + L_(n−1)] / (n−4) = B_n + n−5 > B_n.
```
The possibility of fewer low-weight deletions only increases the bound.

## Third weight by induction

The n=8 value is 56=C_8 by the exact replay. Take n≥9 and exclude the first and second classes. If two deletions have positive weight at most second, their supports each lie on at most three vertices (either one edge or two adjacent edges, using the second-weight classification). Therefore at most eight vertices are forbidden for the common root, and patching gives at most five exceptional edges. The bounds above exclude sizes 3–5 at C_n or below; two disjoint edges attain exactly C_n.

In the remaining case at most one deletion has either positive low weight, and at most one is trivial. Counting deletion appearances gives
```
[(n−2) C_(n−1) + L_(n−1)] / (n−4)
  = C_n + n−3 − 8/(n−4) > C_n.
```
So every third-weight representative is of the claimed type. Distinct two-edge supports give distinct quotient classes for n≥7: their difference has at most four edges, whereas a nonempty switch cut has at least n−1 edges and a complemented cut has at least binom(n,2)−floor(n²/4)>4. Thus the second coefficient of the weight enumerator is n binom(n−1,2), and the third is 3 binom(n,4), in the ranges stated above.

## Base replay

Fix the root star to all positive, then use reversal to fix one additional leaf edge. The remaining bits exhaust the quotient. The following returns the first five histogram entries through n=8 and independently verifies the small bases (the last loop takes longer because it tests all 2²⁰ words).

```js
function verify(){
const reports=[];
for(let n=4;n<=8;n++){
 let E=[],idx=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){
   if(i===1&&j===2)continue;
   idx[i][j]=idx[j][i]=E.length;E.push([i,j]);
 }
 let C=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
   for(const cyc of [[i,j,k,l],[i,j,l,k],[i,k,j,l]]){
     let s=0;for(let m=0;m<4;m++){let t=idx[cyc[m]][cyc[(m+1)%4]];if(t>=0)s|=1<<t;}
     C.push(s);
   }
 }
 const parity=s=>{s^=s>>>16;s^=s>>>8;s^=s>>>4;return (0x6996>>>(s&15))&1;};
 const bins=new Map();
 for(let x=0;x<(1<<E.length);x++){
   let w=C.reduce((s,y)=>s+parity(x&y),0);
   bins.set(w,(bins.get(w)||0)+1);
 }
 reports.push([n,[...bins].sort((a,b)=>a[0]-b[0]).slice(0,5)]);
}
return reports;
}
console.log(JSON.stringify(verify()));
```

This gives an exact second separation tier for any rounded-phase argument based on the number of changed cycle coefficients. It does not, by itself, shorten the numerical read bank.
