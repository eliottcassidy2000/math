# Five full Gilbreath color rows plus a 3,304-bit sixth-row sidecar

The [five-row threshold startup](https://github.com/eliottcassidy2000/math/blob/c238c816f703e5f9087fff57686ea0e428654f85/research/littlewood-gilbreath-five-color-row-threshold-at-45.md) needs one upper bound, at cut 45, to clear the wall through depth 86. The [six-row bulk reset](https://github.com/eliottcassidy2000/math/blob/61437524d84dc9f98c71a7d181a9ee33734db4c2/research/hardy-gilbreath-six-row-global-reset-hot-addresses.md) can use five complete off-wall rows plus **3,304 named physical bits** in row 6 (2,411 two's bits and 893 four's bits). It uses no threshold. Together they certify all 8,191 finite wall depths. The full sixth row has 16,370 nonparity bits, so this deletes about 80% of its physical measurements. This is not a five-row-only bulk reset.

## The last-row sign lemma

If neighboring children have prescribed residues a and b modulo 2^s, then the absolute difference is congruent to either r or -r, where r=a-b modulo 2^s. There are at most two possibilities, irrespective of the number of exact integer states. When r and -r differ, their lowest differing bit is the bit of value 2^(v2(r)+1): their difference is 2r. Thus one named raw bit distinguishes them. No XOR is needed. If there are no states realizing the rejected residue, there is no need to read even that bit.

At each append, first impose the five full off-wall colors. Look at successors rejected by the full sixth off-wall color. If there are any, one physical bit of row 6 removes them all, and otherwise read nothing. Induction keeps exactly the six-row integer diagonal frontier, preserving the reset at row 86. The 3,304 count is exact **for keeping that full frontier at every step while only choosing sixth-row bits at the current append**. A reset-only verifier might leave some rejected successors alive or eliminate them later, so its optimum may be lower. The published schedule can be generated from the replay and fixed in advance; producing it here uses the full archive, while using it does not query unselected colors.

The startup/threshold and bulk/sidecar use different inputs. No wall color, exact gap, later row, or divisibility check is used. The upper-bound bit at cut 45 indirectly fixes that initial prefix in this canonical-residue model. This is a finite supplied-data certificate, not Gilbreath for unbounded primes.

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
const step=(d,u)=>{const f=[u];for(let j=0;j<Math.min(d.length,D);j++)f.push(Math.abs(f[j]-d[j]));return f;};
function scan(bank=null){
 const chosen=[], hot=[];let peak=0,a=[],live=[[]];
 for(let n=1;n<=N;n++){
  a=step(a,actual[n-1]);const out=new Map(), signs=new Set();
  for(const d of live)feed:for(let u=a[0]&7||8;u<=36;u+=8){
   const f=[u],h=Math.min(d.length,D);
   for(let j=1;j<=Math.min(h,5);j++){
     const v=Math.abs(f[j-1]-d[j-1]);if(j!==n-1&&((v^a[j])&7))continue feed; f.push(v);
   }
   if(h>=6){
     const v=Math.abs(f[5]-d[5]),m=n===7?0:(v^a[6])&6;f.push(v);
     if(m){
       if(!bank){signs.add(m); continue feed;}
       const reports=bank[n-1];if(reports.some(r=>r===6?(m===2||m===4):m&r))continue feed;
       throw Error("lost exact frontier");
     }
   }
   for(let j=f.length;j<=h;j++)f.push(Math.abs(f[j-1]-d[j-1]));
   if(n>87&&f[D]>1)hot.push(n);
   out.set(String.fromCharCode(...f),f);
  }
  if(!out.size)throw Error("empty");
  live=[...out.values()];peak=Math.max(peak,live.length);
  const raw=[2,4].find(b=>[...signs].every(m=>m&b));
  const pair=[2,4,6].find(b=>[...signs].every(m=>b===6?(m===2||m===4):m&b));
  chosen.push(!signs.size?[]:pair?[pair]:[2,4]);
 }
 return {chosen,hot,peak};
}

const r=scan();
const n2=r.chosen.filter(b=>b.join()==="2").length;
const n4=r.chosen.filter(b=>b.join()==="4").length;
if(n2!==2411||n4!==893||r.chosen.flat().length!==3304||r.hot.length)throw Error("sparse row mismatch");
console.log({physicalBits:n2+n4,twosBits:n2,foursBits:n4,peak:r.peak,hot:r.hot.length});

```
