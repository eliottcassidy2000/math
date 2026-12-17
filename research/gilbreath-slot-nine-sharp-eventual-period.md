# The one-bit ninth-gap rule needs period 15 and both exceptions

A [one-bit sensor](https://github.com/eliottcassidy2000/math/blob/3dc2ce8947b30d11252dee3f4610cf9ce45ace6d/research/gilbreath-gap-nine-one-universal-bit-two-exceptions.md) decides the width-13 first failure using a period-15 rule with exceptions at 12 and 16. **Even allowing arbitrarily many finite exceptions, no background period below 15 works. At period 15 the exceptional set must contain both 12 and 16.** This concerns a record-independent bit from the actual ninth half-gap; the record is still available for decoding.

Let M=3·5·7·11·13·17·19·23. The numeric witnesses below all have the same pinned and inventory record within each pair, different first failures, and a shared start phase at every prime. In a witness involving an unpinned value x, replace all occurrences of x in both words by x+kM. This preserves the inventory and the small prime wheels. There are at most 28 desired offsets, so all larger prime wheels always pass. The first-failure distinction is stable on the positive ray: before the stated first failure the left entries equal 1, and the first failing entry is either constant or an affine function of x with nonzero slope. The replay checks this ray exactly by symbolic affine differences, not by finite samples.

For each period m≤15, to preserve x mod m as well simply replace x by x+k·mM. Consequently every witness involving an unpinned x forces the background color of residue x mod m, regardless of the finite exceptions. Each pinned literal can have its own color. For m<15, the resulting finite inequality graph has an odd cycle, even allowing all seven pinned literals to be exempt from the periodic rule. At m=15 the witness (16,61) forces 16 to differ from the background color at residue 1. The edges (6,12) and (6,8) force 12 and 8 to have equal actual colors. The witness (8,132) forces the background at residue 12 to differ from 8 and hence from 12. So 12 must be another exception.

This is a lower bound for eventual periodicity in the all-prime wheel model, not a claim about realized consecutive-prime windows.

```js
const W={"8,129":[[1,2,4,8,10,8,10,8,129,10,8,10,2],[1,2,4,8,10,8,129,10,8,10,8,10,2],8,6],"8,177":[[1,2,4,8,10,8,10,8,177,10,8,10,5],[1,2,4,8,10,8,177,10,8,10,8,10,5],8,6],"10,79":[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6],"10,184":[[1,2,4,8,10,8,10,8,184,8,10,8,1],[1,2,4,8,10,8,184,8,10,8,10,8,1],8,6],"4,10":[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5],"8,105":[[1,2,4,8,16,2,4,8,105,16,2,4,8],[1,2,4,8,105,16,2,4,8,16,2,4,8],6,4],"2,63":[[1,2,4,8,16,2,4,8,63,4,8,16,2],[1,2,4,8,63,4,8,16,2,4,8,16,2],6,4],"2,123":[[1,2,4,8,16,2,4,8,123,4,8,16,2],[1,2,4,8,123,4,8,16,2,4,8,16,2],6,4],"4,67":[[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4],6,4],"6,12":[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12],"8,24":[[1,2,4,8,10,8,10,8,24,10,8,10,3],[1,2,4,8,10,8,24,10,8,10,8,10,3],8,6],"16,61":[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4],"6,8":[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6],"8,132":[[1,2,4,8,10,8,10,8,132,10,8,10,2],[1,2,4,8,10,8,132,10,8,10,8,10,2],8,6]};
const P=[2,4,6,8,10,12,16], primes=[3,5,7,11,13,17,19,23];
const record=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()].join("|");
const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
function dep(w,x=null){
 let r=w.map(v=>[v,+((x!==null)&&x===v)]);
 for(let d=0;r.length;d++){
  if(r[0][0]!==1||r[0][1]!==0){if(r[0][0]===1)throw Error("unstable first failure");return d;}
  r=r.slice(1).map(([a,b],i)=>{const [u,v]=r[i];let c=a-u,k=b-v;
   if(c*k<0)throw Error("possible sign switch");
   return c<0||k<0?[-c,-k]:[c,k];});
 }
 return 13;
}
function numeric(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}return 13;}
for(const [key,[a,b,d,e]] of Object.entries(W)){
 const pair=key.split(",").map(Number),x=pair.find(n=>!P.includes(n))??null;
 if(record(a)!==record(b)||d===e||[a[8],b[8]].sort((u,v)=>u-v).join()!==key)throw Error("record");
 if(x===null?(numeric(a)!==d||numeric(b)!==e):(dep(a,x)!==d||dep(b,x)!==e))throw Error("depth");
 const H=new Set([...off(a),...off(b)]);
 if(H.size>28||!primes.every(p=>new Set([...H].map(h=>h%p)).size<p))throw Error("wheel");
}
function odd(m){
 const G=new Map(), node=x=>P.includes(x)?"p"+x:"r"+x%m;
 for(const k of Object.keys(W)){const [u,v]=k.split(",").map(x=>node(+x));
  if(!G.has(u))G.set(u,[]);if(!G.has(v))G.set(v,[]);G.get(u).push(v);G.get(v).push(u);}
 const C=new Map();
 for(const s of G.keys())if(!C.has(s)){let q=[s];C.set(s,0);
  for(let i=0;i<q.length;i++)for(const v of G.get(q[i])){
   if(C.get(v)===C.get(q[i]))return true;
   if(!C.has(v)){C.set(v,1-C.get(q[i]));q.push(v);}}}
 return false;
}
for(let m=1;m<15;m++)if(!odd(m))throw Error("lower period "+m);
```
