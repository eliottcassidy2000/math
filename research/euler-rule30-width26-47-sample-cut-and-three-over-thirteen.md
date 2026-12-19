# Rule 30 width 26: a 47-sample cut lowers the elapsed bound to 3/13

In the [width-26 product model](https://github.com/eliottcassidy2000/math/blob/15cc323a99a485652e43174018040d81f22f303e/research/rule30-width26-time-share-forty-over-173.md), the 40/173 extremizer is excluded from **all** width-26 starting words already by the first 47 samples. Use this complete gap factor:
```
111113411113411113
```
It has 18 gaps and total duration 48 samples; the impossible sample is the third sample in the last gap. This strengthens the [56-sample cut](https://github.com/eliottcassidy2000/math/blob/7a86afe37f5b1e99153773fec917729a0f7d3c6b/research/gauss-rule30-forty-over-173-raw-fifty-six-sample-cut.md) on the same word.

In the resulting product there are 10,548 vertices and 19,191 edges. If K is the number of three-zero gaps and L is duration, a potential with range [0,284] gives 52K−3L≤284 on all complete intervals. Thus the asymptotic elapsed share 4K/L is at most **3/13**, strictly below 40/173. The revised product itself has a tight cycle at state 8203 with gap word
```
111341111341134111341411134141341134111341411134111
```
It has K=9 and L=156. Its lift is not certified, so this is not an exact width-26 rate or a result for the single-impulse center.

## Replay

Use the published width-26 article's fullScan, changing just W from 24 to 26. Scan the new factor from phase zero for 47 samples. It begins with all 2^26 starting words and uses both choices of exterior at both substeps. The last four resulting state-counts are 2295, 1999, 2328, 0. Hence the 47-sample prefix is forbidden with no stable-start assumption. Then apply the published cut routine to its final 10,562-state product G:
```js
G=cut(G,"111113411113411113");
if(G.length!==10548||G.flat().filter(v=>v>=0).length!==19191)throw Error("graph");
const P=new Int32Array(G.length);
for(let moved=true,i=0;moved;i++){
 if(i>30)throw Error("cycle or implementation fault");
 moved=false;
 for(let u=0;u<G.length;u++)for(let g=1;g<=4;g++){
  const v=G[u][g-1],p=P[u]+52*(g===3)-3*(g+1);
  if(v>=0&&P[v]<p){P[v]=p;moved=true;}
 }
}
if(Math.max(...P)!==284)throw Error("potential");
let K=0,L=0,u=8203;
for(const g of "111341111341134111341411134141341134111341411134111"){
 u=G[u][+g-1];K+=g==="3";L+=+g+1;
}
if(u!==8203||K!==9||L!==156||52*K!==3*L)throw Error("cycle");
```
