# Eight wheel predicates and thirteen color rows force a full binary reset

On the measured 8,192 half-gap panel starting at prime 3, give the source residues modulo 8, positivity, cap 36, and off-wall residues modulo 8 only in rows 1–13. There is no measurement of a wall color, later off-wall color, exact gap, or extra prime anchor. Test the reconstructed mark modulo 3 at cuts 5, 7, 10, 12, 13; modulo 5 at cuts 8 and 12; and modulo 7 at cut 8. This is [Heraclitus's eight-predicate bank](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md).

* With the wheel, no prefix at append 84 has a previous bad wall, so all walls through depth 83 are binary. The scan peaks at 4,699 states.
* Without **any** wheel tests, no legal prefix gives an off-wall entry above 1 at depth 83 across the whole panel. This is the full-row reset method of [Paley's fifteen-row result](https://github.com/eliottcassidy2000/math/blob/c298b6bec1bcb25a708d7f1fb6636bb94e2c77fb/research/gilbreath-ten-wheel-predicates-fifteen-rows-binary-reset.md) with two fewer supplied rows. The scan peaks at 8,556 states.
* Thus row 83 is binary everywhere and every later row is obtained by XOR. This certifies the entire finite wall. The separately optimized [nine-test bank on cuts through 10](https://github.com/eliottcassidy2000/math/blob/157766d874957285f787af812175dc58241009f5/research/riemann-gilbreath-cut-ten-wheel-eleven-nine-predicates.md) also clears the wall through row 83 with these same thirteen rows. Its exact splice lower bound still shows nine is optimal in its menu.

One useful failure: row 12 suffices for the **off-wall reset scan** at depth 83, but the eight-predicate scan still has six bad-history keys at append 84 with only twelve supplied rows. Those are prefix survivors, not a proof that all eight-test designs fail with twelve rows. Likewise at thirteen colors a locally legal prefix at append 1,105 can put 2 at depth 82. Its continuation to a full tape is not asserted.

The exact right diagonal is a sufficient state, augmented by the reconstructed running mark until its last tested cut and a historical failure flag through the reset depth. The off-wall scan keeps every locally legal prefix, so an empty set of nonbinary entries is a sound universal finite certificate. The result does not decide Gilbreath's conjecture on the infinite prime tape.

## Replay

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0, witness=Array(depth+1).fill(null);
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u).slice(0,depth+1);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v-data[j])&7)))continue;
 for(let j=0;j<=depth&&j<n-1;j++)if(f[j]>1&&!witness[j])witness[j]=[n,f[j]];
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad,witness};
}


const eight={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
const nine={3:[3],4:[3],5:[3],7:[3],8:[3,5,7,11],10:[3]};
for(const H of [13,12]){
 const color=(_n,j)=>j<=H;
 const tail=sparse(N,color,{},false,83);
 const head=sparse(84,color,eight,true,83);
 const short=sparse(84,color,nine,true,83);
 if(tail.witness[83]||head.bad!==(H===13?0:6)||(H===13&&short.bad))throw Error("unexpected replay");
 console.log({H,earlyBad:head.bad,shortBad:short.bad,earlyPeak:head.peak,tailPeak:tail.peak,localDepth82:tail.witness[82]});
}
```
