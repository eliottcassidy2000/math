# Ten moving Gilbreath fronts attain period 128 at minimum height 52

The [no-doubling-at-front-four theorem](./gilbreath-four-moving-fronts-no-extra-doubling.md) bounds width ten by period 128. The bound is attained: **(52,0,0,41,8,2,10,2,6,6)** is already on an exact period-128 orbit. No initial maximum below 52 can attain it. This extends [Hadamard's width-nine minima](./gilbreath-moving-fronts-period-64-and-minimum-heights.md), in the same synthetic zero-corridor model.

The maximum never increases, so it suffices to search periodic trains. Let the first entry be A. If A=0, deleting that leading zero leaves a width-nine train with the same dynamics and period at most 64. Otherwise the second entry settles in [0,A]. For each later coordinate z whose two drivers a,c are in [0,A], the interval [0,A] is invariant by the endpoint bound. If z>A its update is |z−(a+|a−c|)|, which is at most z and strictly less unless both drivers vanish. Therefore a periodic coordinate is at most A unless both drivers vanish identically. At coordinate three the first driver A is positive. At coordinate four the exception would imply the first four are fixed, after which even all six doublings cannot reach 128. At coordinate five or later the exception again prevents a mandatory doubling. Thus a period-128 train lies entirely within [0,A]; the binary case A=1 has period at most 8.

For a fixed prefix orbit of period p, compose p scalar updates to get the return F. Search x∈[0,A] with F²(x)=x. A fixed point preserves the period; keep only the lower x of each reflected pair, since shifting phase by p exchanges its two values. The third coordinate may give period one or two; the fourth prefix must have period two. Every later coordinate must double. This enumerates all possible saturating periodic trains up to phase. Scanning A in increasing order first succeeds at 52. The search checks both possibilities for the third/fourth prefix, including drivers b=0.

```js
function extend(H,k,c,ans){
 const p=H.length, M=H[0][0];
 if(H[0].length===k)return H;
 const a=H.map(h=>h.at(-1)), b=H.map(h=>Math.abs(h.at(-1)-h.at(-2)));
 const F=x=>{for(let t=0;t<p;t++)x=Math.abs(Math.abs(x-a[t])-b[t]);return x;};
 const nextLen=H[0].length+1;
 const seen=new Set();
 for(let x=0;x<=M;x++){
  const y=F(x);
  const wantDouble=nextLen===3 ? y!==x : (nextLen===4?p===1:true);
  if(wantDouble?(y<=x||F(y)!==x):(y!==x))continue;
  const H2=[]; let z=x;
  for(let t=0;t<p*(wantDouble?2:1);t++){H2.push([...H[t%p],z]);z=Math.abs(Math.abs(z-a[t%p])-b[t%p]);}
  ++c[nextLen];
  if(!ans[nextLen])ans[nextLen]=H2[0];
  const h=extend(H2,k,c,ans);if(h)return h;
 }
 return null;
}
function scan(max,target){
 const c=Array(target+1).fill(0),ans={};
 for(let A=2;A<=max;A++)for(let B=0;B<=A;B++){
  const h=extend([[A,B]],target,c,ans);
  if(h)return {A,B,c,ans,train:h[0],period:h.length};
 }
 return {max,target,c,ans};
}
const r=scan(52,10);
if(r.A!==52||r.period!==128)throw Error("minimum cap");
const seed=[52,0,0,41,8,2,10,2,6,6];
const step=x=>x.map((z,i)=>Math.abs(Math.abs(z-(x[i-1]??0))-Math.abs((x[i-1]??0)-(x[i-2]??0))));
let x=seed.slice(),n=0;
do{x=step(x);n++;if(n>128)throw Error("not periodic");}while(String(x)!==String(seed));
if(n!==128)throw Error("short period");
```
