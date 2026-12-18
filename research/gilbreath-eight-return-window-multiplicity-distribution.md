# An eight-return hub tape carries at most four accepted proper windows

For the cap-291 hub, let W_k be the language tested against all primes individually permissive for k returns. Call a named proper subwindow of an eight-return tape accepted if its words pass its own shorter bank. The [eight-return interior deck](https://github.com/eliottcassidy2000/abstract-structures/blob/007e47c226343137ed3ca4033e1863fe5a3f7aca/abstract-concepts/gilbreath-eight-return-window-deck-interior-survival.md) and [mixed four/five exclusion](https://github.com/eliottcassidy2000/math/blob/e1407e5e366e0498ee1063a3607620436a87554b/research/cauchy-gilbreath-eight-return-joint-window-exclusion.md) count named larger windows. The complete proper-window **multiplicity distribution** across W_8 is:

| Number of accepted proper windows | Eight-return tapes |
|---:|---:|
| 0 | 2,105,322,170,188 |
| 1 | 315,389,009,120 |
| 2 | 15,671,326,202 |
| 3 | 244,250,474 |
| 4 | 604,438 |
| ≥5 | 0 |

There are eleven different four-window configurations with nonzero count. The largest, 122,112 tapes, has four consecutive passing two-return windows at starts 2,3,4,5 (one-based). **Exactly 180 tapes have four passing windows and also a passing five-window.** Their unique configuration as (length,start) pairs is (2,4),(3,1),(3,6),(5,2). The two three-windows straddle the five-window. These counts are exact, not averages fit to independent window indicators.

## Boolean-moment replay

Since W_1, W_6 and W_7 are empty, only lengths 2,3,4,5 can contribute. Use the [ordered diagram implementation](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md), with the same five digits per physical return. Inside its solve routine factor the code that builds a prime's OR of phase boxes into build(H,k,off). In that piece start the backward coordinate index at 5(off+k) and loop j=k−1,…,0. This places H's length-k test in the marked interval. Its tails and leading unused coordinates are skipped by normal decision-diagram reduction. Return build as another method. Within solve's full-bank loop use build(H,m,0), otherwise leaving the code unchanged. The following driver then uses only Boolean intersections and exact BigInt counts:
```js
const z=solve(8), and=(x,y)=>{z.clear();return z.apply(x,y,true)};
let tests=[];
for(let k of [2,3,4,5]) {
 const A=gen(k);
 for(let off=0;off+k<=8;off++){
  let v=z.state;
  for(const {H} of A){v=and(v,z.build(H,k,off));if(!v)break;}
  if(v)tests.push([k,off+1,v]);
 }
}
const f=[], occupied=[], maxFixtures=new Map();
function visit(v,i,L){
 const n=L.length,c=z.count(v);
 f[n]=(f[n]??0n)+c;
 occupied[n]=(occupied[n]??0)+1;
 if(n===4)maxFixtures.set(JSON.stringify(L),c);
 for(let j=i;j<tests.length;j++){
  const w=and(v,tests[j][2]);
  if(w)visit(w,j+1,[...L,tests[j].slice(0,2)]);
 }
}
visit(z.state,0,[]);
const hist=f.slice();
for(let k=f.length-1;k>=0;k--){
 let cf=1n;
 for(let j=k+1;j<f.length;j++){cf=cf*BigInt(j)/BigInt(j-k);hist[k]-=cf*hist[j];}
}
if(hist.join()!=="2105322170188,315389009120,15671326202,244250474,604438")
 throw Error("histogram");
if(occupied.join()!=="1,15,53,51,11")throw Error("supported intersections");
if(maxFixtures.get("[[2,4],[3,1],[3,6],[5,2]]")!==180n)throw Error("long card");
```

If a tape has t accepted windows, it contributes binom(t,j) to f_j, the sum of all j-test intersection counts. The algorithm recursively prunes only intersections already empty; their supersets cannot occur. Backward binomial inversion gives the number at each exact t. The moments are 2,436,627,360,422; 347,466,830,698; 16,407,704,252; 246,668,226; 604,438, so the sum of counts from isolated window tests would overcount substantially. This is a joint named-deck calculation, analogous to maintaining named tournament deletion cards before pooling them. It is not a certificate of a consecutive-prime run or a result about the leading Gilbreath wall.
