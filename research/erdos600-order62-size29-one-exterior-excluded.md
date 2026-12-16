# At largest fiber 29, a Schläfli competitor must occupy one whole page

A cap-two page-local lift of the fixed 27-site Schläfli host at total order 62, largest fiber 29, can beat 648 edges only if **all 62 vertices occupy one marked page**. This removes the one-exterior case left by the [61-vertex page reduction](https://github.com/eliottcassidy2000/math/blob/538f36353e12a9423656291c7ce2cfa2769973cb/research/erdos600-order62-size29-exterior-mass-one.md). It does not settle the isolated 62-vertex pages or the unrestricted Erdős problem.

A page with 61 vertices leaves one exterior vertex. Its maximum exterior contribution in that reduction is 5·floor(1²/4)=0. Equivalently, any edge incident to that vertex would require a second old page meeting the marked page in two sites; uniqueness of the page on each old edge prohibits that. All the necessary counts are therefore on a tripartite page of sizes (a,b,29) with a+b=32, a≤b.

Apply the [general minimum-hole-reserve replay](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) to these dimensions. The two records reaching the final reserve check occur at a=b=16. The maximum across their final conditional caps is 576. This is **not** a 576-edge cap on all 61-vertex pages: the other records were eliminated already at the threshold 648.

| a | anchored | one-axis | lean | both directional shadows | overlap-price screen |
|---:|---:|---:|---:|---:|---:|
| 9 | 0 | 0 | 0 | 0 | 0 |
| 10 | 0 | 0 | 0 | 0 | 0 |
| 11 | 12 | 0 | 0 | 0 | 0 |
| 12 | 1496 | 401 | 0 | 0 | 0 |
| 13 | 4058 | 2760 | 0 | 0 | 0 |
| 14 | 6292 | 5212 | 74 | 0 | 0 |
| 15 | 7713 | 6815 | 503 | 0 | 0 |
| 16 | 8188 | 7354 | 763 | 2 | 2 |

The last check first forces a reserve in every row and column by counterfactual bounds on one named row or column. Those same omitted holes then have to exist outside the link rectangles. This is stronger than separately choosing an attractive hole arrangement for each link. The pricing optimizer only proposes dual weights; the replay rounds them nonnegatively and checks every residual coefficient before computing the upper bound.

## Replay

Use the cited JavaScript through the definition of F, then replace its original driver beginning with anchored(14,18,30,648) by the block below.

```js
const want=[[0,0,0,0,0],[0,0,0,0,0],[12,0,0,0,0],[1496,401,0,0,0],
            [4058,2760,0,0,0],[6292,5212,74,0,0],[7713,6815,503,0,0],[8188,7354,763,2,2]];
let hi=0,nfinal=0;
for(let a=1;a<=16;a++){
 const b=32-a,c=29,lim=648;
 if(local(a,b,c)<=lim){if(a>=9)throw Error('board census');continue;}
 if(a<9)throw Error('local screen');
 records.length=0;anchored(a,b,c,lim);
 const count=[records.length,0,0,0,0];
 for(const w of records){
  const [a,b,c,x,U,V,E,J]=w;
  if(!F.every(fn=>fn(w)>lim&&fn([b,a,c,x,V,U,E,J])>lim))continue;count[1]++;
  if(LPleanPlain(w)[0]<=lim)continue;count[2]++;
  if(LPlean(w)[0]<=lim)continue;count[3]++;
  if(LP(w)[0]<=lim)continue;count[4]++;
  const T=dual(w,lim,true),dm=deriveMin(w,T);
  if(!dm)continue;
  const [mins]=dm,z=LP(w,minType(w,T,mins),-1,-1,mins)[0];
  if(z>lim)throw Error('surviving reference');
  hi=Math.max(hi,z);nfinal++;
 }
 if(String(count)!==String(want[a-9]))throw Error('reference ledger '+a);
}
if(nfinal!==2||hi!==576)throw Error('reserve ledger');
```
