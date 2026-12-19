# Five-color Gilbreath bulk reset cannot occur by depth 89

The [five-row wall certificate](https://github.com/eliottcassidy2000/math/blob/c238c816f703e5f9087fff57686ea0e428654f85/research/littlewood-gilbreath-five-color-row-threshold-at-45.md) does not give the bulk reset at 86, and the obstruction is small. On the 8,192-half-gap panel, replace half-gap **295** from 11 to 35 (zero-based). This alters none of the five measured off-wall rows or the cut-45 threshold. It leaves nonbinary off-wall values through row **87**.

Add two more replacements, **291: 9→17** and **293: 8→16**. These leave exactly the same measured five-row data and the same entire sixth-row mod-8 discrepancy pattern as the one-edit tape. Yet the three-edit tape has height **2 at row 89, column 290**. Thus five rows without a sidecar do not force a binary off-wall reset before 90, even with the startup threshold held exact. Binarity off the wall is monotone with depth on any fixed tape, since later off-wall cells have two off-wall parents.

Both full tapes differ from the measured sixth-row colors in exactly the following bits (append, depth, bit value): `(296,6,2), (296,6,4), (298,6,4)`. This is a concrete distinction between observing the same sixth-row residue defect and carrying its integer causal history. Either tape is disallowed by the [3,304-bit exact-frontier sidecar](https://github.com/eliottcassidy2000/math/blob/f3b8bd7d1b3567d25ad60fc944b18e472718e5d5/research/littlewood-gilbreath-five-rows-sparse-sixth-binary-reset.md). These are admissible supplied-color alternatives, not alternative consecutive-prime sequences.

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=86, P=[3,5,7], actual=primePanel();

function witness(edits){
 let a=actual.slice(),b=actual.slice();
 for(const [i,old,u] of edits){
   if(b[i]!==old||u<1||u>36||((u-old)&7)||i<45)throw Error("bad edit");
   b[i]=u;
 }
 const reports=[],hot=[];
 for(let j=1;j<=90;j++){
  const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
  a=step(a);b=step(b);
  if(j<=5&&b.some((v,i)=>i&&((v^a[i])&7)))throw Error("measured color changed");
  if(j===6)for(let i=1;i<b.length;i++)for(const m of [2,4])if((b[i]^a[i])&m)reports.push([i+j+1,j,m]);
  if(j>=86)for(let i=1;i<b.length;i++)if(b[i]>1)hot.push([j,i,b[i]]);
 }
 return {reports,hot};
}
const a=witness([[295,11,35]]),b=witness([[291,9,17],[293,8,16],[295,11,35]]);
if(a.hot.at(-1).join()!=="87,292,2"||b.hot.at(-1).join()!=="89,290,2"||a.reports.join()!==b.reports.join())throw Error("bad witness");
console.log({a,b});

```
