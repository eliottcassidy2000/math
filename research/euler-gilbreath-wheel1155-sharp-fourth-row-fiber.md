# Sharp fourth-row marked fiber on wheel 1155

Extending the [third-row maximum](https://github.com/eliottcassidy2000/math/blob/bf623f89f3682569e54040cd9f7d68b52f35697a/research/euler-gilbreath-five-symbol-wheel1155-third-row-95551488.md) on the same finite wheel, the largest five-symbol fiber with initial four gaps, entire fourth difference row, span, and final four-entry right register fixed is **679,477,248 = 2^23·3^4**.

An attaining word has 175 gaps. Start at residue 523 with gaps (2,1,2,4), spend 9 to reach residue 541 in state (541,4,2,1,1). The next 171 gaps spend 618 and end at (622,4,1,1,1). Thus the total span is 627. The upper capture is independent of the supplied span. On all 3,178 initial states, iterate the five labelled transfers and retain only componentwise-undominated count vectors. Their largest coordinate over every nonempty layer is 679,477,248, first at step 171. The wheel's independent length bound cuts the sweep off by 268 and the witness has the entire maximum at one exact span.

## Local factorization

The endpoint-restricted graph has maximum width **4** and **88 singleton layers**. Their nontrivial consecutive factors are **15 binary, 4 ternary and 4 quaternary**, giving 2^15·3^4·4^4. The degree-three maximum was 2^17·3^6. Their ratio is 64/9, not a power of two. The comparison does not imply inclusion of the two fibers.

Physical spans from residue 541 for the four quaternary pieces are **228–249, 270–288, 333–354, and 375–393**. These are local sections in the common integral span, rather than indices in difference rows. The largest factor remains four despite hundreds of millions of full tapes.

## Reproduction

Use the `autom`, `sparse`, and upper sweep of the [third-row replay](https://github.com/eliottcassidy2000/math/blob/bf623f89f3682569e54040cd9f7d68b52f35697a/research/euler-gilbreath-five-symbol-wheel1155-third-row-95551488.md), changing autom(1155,3) to autom(1155,4). Its upper assertions become N=3178, best=679477248, first=171, tot=1358954496, and empty terminal antichain. For the span and singleton checks append the following after constructing S,T:
```js
const id=new Map(S.map((x,i)=>[x.join(),i])),w="101000011110113021000000000011001102001101101101100111111110000001111011011011111100111111001111110110110111100000011111111001101101101100201100111111111100120311011110000",
 s=id.get("541,4,2,1,1"),z=id.get("622,4,1,1,1");
let H=new Map([[s+",0",1]]),F=[new Map([[s,1]])],R=Array(w.length+1);
R[w.length]=new Map([[z,1]]);
for(let d of w){
 const J=new Map(),K=new Map();
 for(let [key,x] of H){
  let [i,p]=key.split(",").map(Number);
  for(let a of T[i][+d]){const k=[a,p+S[a][1]].join();J.set(k,(J.get(k)||0)+x);}
 }
 for(let [i,x] of F.at(-1))for(let a of T[i][+d])K.set(a,(K.get(a)||0)+x);
 H=J;F.push(K);
}
if(H.get(z+",618")!==679477248||F.at(-1).get(z)!==679477248)throw Error("span");
for(let t=w.length-1;t>=0;t--){
 const J=new Map();for(let i of F[t].keys()){
  let x=T[i][+w[t]].reduce((a,j)=>a+(R[t+1].get(j)||0),0);if(x)J.set(i,x);
 }R[t]=J;
}
const C=[];
for(let t=0;t<R.length;t++)if(R[t].size===1){
 let i=R[t].keys().next().value;C.push([((S[i][0]-541+1155)*578)%1155,F[t].get(i)]);
}
const G=C.slice(1).map(([p,c],i)=>[C[i][0],p,c/C[i][1]]).filter(x=>x[2]>1);
if(C.length!==88||Math.max(...R.map(a=>a.size))!==4||
 [2,3,4].map(x=>G.filter(a=>a[2]===x).length).join()!=="15,4,4"||
 G.filter(a=>a[2]===4).map(a=>a.slice(0,2).join("-")).join()!=="228-249,270-288,333-354,375-393")
 throw Error("seams");
```
This is an exact finite admissible-word quotient, not actual prime realization.
