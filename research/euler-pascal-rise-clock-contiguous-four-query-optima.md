# Four contiguous XOR probes certify the long rise clock

The [row-174 long plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) requires four toggles. Arbitrary XORs need four probes, individual coordinates five. The intermediate restriction to **contiguous** input-parity intervals still needs exactly **four** probes. On the actual 12-coordinate word there are **1,972** four-interval banks, but only one minimizes the total span:
```
inclusive input range   response
[1,2]                    1
[3,3]                    1
[4,4]                    1
[12,12]                  0
```
Its total span is 5, and its maximum interval length is 2, also optimal. The first three reports are not merely evidence of broad parity balance. In toggle coordinates d they give d2=1, d1+d3=1, and d1+d2+d3+d4=1. Hence d4=1 and exactly one of d1,d3 is 1. The final two singleton reports differ, so x4+x12=1 forces odd weight among d9,…,d12. Those three disjoint requirements plus d2 force four toggles. No four singleton reads work by the earlier coordinate theorem; therefore total span at least five and maximum span at least two. The lower bound of four even for adaptive unrestricted XOR probes is in the same theorem.

**Count and uniqueness.** A bank gives the same transcript on a bad word iff its dot products vanish on the inverse-Pascal difference of that word from the actual word. Cover all 299 low-weight toggle words using the 78 physical intervals, counted without order or repetitions. A 299-bit set records the words excluded by each interval.

```js
const s=12,pop=x=>x?1+pop(x&(x-1)):0;
function pas(y){
 let a=0;for(let i=0;i<s;i++){let v=0;for(let j=i;;j=(j-1)&i){
   v^=y>>j&1;if(!j)break;
 }a|=v<<i;}return a;
}
const actual=pas((1<<1)|(1<<2)|(1<<3)|(1<<11));
const bad=Array.from({length:1<<s},(_,i)=>i)
 .filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const F=(1n<<BigInt(bad.length))-1n,E=[];
for(let a=0;a<s;a++)for(let b=a+1;b<=s;b++){
 let m=(1<<b)-(1<<a),v=0n;
 bad.forEach((u,i)=>{if(pop(u&m)%2)v|=1n<<BigInt(i);});
 E.push([a+1,b,b-a,v]);
}
let best=Infinity,count=0,short=[];
function f(i,B,v,d){
 if(d===0){
  if(v!==F)return;
  count++;const w=B.reduce((a,e)=>a+e[2],0);
  if(w<best){best=w;short=[];}
  if(w===best)short.push(B.map(e=>e.slice(0,2)));
  return;
 }
 for(let j=i;j<=E.length-d;j++)f(j+1,[...B,E[j]],v|E[j][3],d-1);
}
f(0,[],0n,4);
if(bad.length!==299||count!==1972||best!==5||
 JSON.stringify(short)!=="[[[1,2],[3,3],[4,4],[12,12]]]")throw Error("census");
```
The observations are parities of a previously binary starting row, not raw prime-gap queries. The result concerns this finite rise-clock witness, not a proof of prime renewal.
