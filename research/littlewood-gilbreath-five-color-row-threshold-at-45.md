# Five color rows: first successful threshold startup at cut 45

Five measured off-wall mod-8 rows and the single question **“is endpoint 45 below 212?”** certify every leading wall value through depth 86 on the finite cap-36 Gilbreath panel. The actual mark is 211. With the same inputs, cut 44 leaves 1,151 bad terminal states. A bad history rejoins the exact integer diagonal at append 87 and extends by the true suffix; its marks agree with the actual marks through cut 44. Thus no earlier threshold can rule it out.

The arithmetic comparison is stronger than a primality check: every half-gap in the relevant actual prefix is the smallest positive representative of its mod-8 color. A candidate mark is the actual mark plus a nonnegative multiple of 16, so the accepted threshold indirectly fixes the entire prefix through its cut. The exact diagonal verifier sees the threshold, source residues, and measured off-wall colors, but no measured wall colors.

This confirms the adjacent [six-row boundary at cut 29](https://github.com/eliottcassidy2000/math/blob/76fb5f7c6b5d15bd09ffb992b6f883fa5f02a555/research/gilbreath-single-upper-threshold-all-first-84-sites.md). **Five rows certify the startup only**; the bulk five-row reset is not established here.

```js
const a=[],z=new Uint8Array(600),mark=[];let p0=3;
for(let p=2;a.length<87;p++)if(!z[p]){
 if(p>=z.length)throw Error("sieve");
 for(let q=p*p;q<z.length;q+=p)z[q]=1;
 if(p>3){a.push((p-p0)/2);mark.push(p);p0=p;}
}
if(a.some(u=>u<1||u>8)||mark[43]!==199||mark[44]!==211)throw Error("prefix");
function scan(h,c){
 let a0=[],L=[{d:[],b:false}];
 for(let n=1;n<=87;n++){
  const u0=a[n-1],q=[u0];for(let j=1;j<=a0.length;j++)q.push(Math.abs(q[j-1]-a0[j-1]));a0=q;
  const X=new Map();
  for(const {d,b} of L) feed:for(let u=u0;u<=(n<=c?u0:36);u+=8){
   const f=[u];for(let j=1;j<=d.length;j++){
    const v=Math.abs(f[j-1]-d[j-1]);if(j<=h&&j!==n-1&&((v^a0[j])&7))continue feed;f.push(v);
   }
   const B=b||f.at(-1)>1;X.set(String.fromCharCode(...f)+(B?"!":""),{d:f,b:B});
  }
  L=[...X.values()];
 }
 const bad=L.filter(s=>s.b);
 return [bad.length,bad.some(s=>s.d.every((v,j)=>v===a0[j]))];
}
const r=[scan(5,44),scan(5,45),scan(6,28),scan(6,29)];
if(JSON.stringify(r)!=="[[1151,true],[0,false],[101,true],[0,false]]")throw Error("mismatch");
console.log(r);
```
