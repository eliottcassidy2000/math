# Depth-86 Gilbreath reset with a 476-bit state-capped sidecar

On the 8,192-gap cap-36 panel, five full off-wall rows, the cut-45 threshold, and **476 extra physical bits** certify the earlier binary reset at depth 86. Of these 211 are from row six and 265 from higher rows. This trades a wider menu of addresses for fewer reads than the [2,759-bit sixth-row-only sidecar](https://github.com/eliottcassidy2000/math/blob/ee4ff693a82dd91d74eabd8d19f544de34ab274b/research/littlewood-gilbreath-sixth-row-sidecar-one-append-lookahead.md). For a later reset, [five rows and the threshold alone already give depth 90](https://github.com/eliottcassidy2000/math/blob/d48e93ffff85f05cb4b08e2d9b6865024d04b280/research/hadamard-gilbreath-five-row-exact-reset-90.md).

This is an upper bound, not an optimum. It deliberately does **not** recover a richer reference frontier. Enumerate states compatible with all supplied data, branch on each allowed half-gap, and add a measured bit if needed to remove hot states or keep at most 2,500 distinct diagonals. The cap itself never removes a state; every elimination is supported by an actual named color bit. In particular nothing is silently dropped from the exact state set. The cap keeps the replay small even when five rows by themselves leave many compatible diagonals.

The cut-45 comparison fixes all half-gaps through the cut indirectly: their actual values are each the minimum positive representative of the supplied source color, and a single upward lift increases the endpoint by at least 16. In the reset replay this is the only use of arithmetic. The [established wall startup](https://github.com/eliottcassidy2000/math/blob/c238c816f703e5f9087fff57686ea0e428654f85/research/littlewood-gilbreath-five-color-row-threshold-at-45.md) handles the depth-86 wall cell separately. The generator may consult the full archive to select addresses; the second replay uses a fixed address schedule and checks only the supplied bits. No off-wall color after row 86 or measured wall color is used.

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
function scan(limit, K=N, fixed=null){
 let states=new Map([["",[]]]), A=[],peak=1, selected=[],hot=[];
 const step=(d,u)=>{const f=[u];for(let j=0;j<Math.min(d.length,D);j++)f.push(Math.abs(f[j]-d[j]));return f;};
 for(let n=1;n<=K;n++){
  A=step(A,actual[n-1]);let out=new Map();
  const lo=n<=45?actual[n-1]:A[0]%8||8,hi=n<=45?lo:36, wants=fixed?.get(n)||[];
  for(const d of states.values())feed:for(let u=lo;u<=hi;u+=8){
   const f=[u], h=Math.min(d.length,D);
   for(let j=1;j<=Math.min(5,h);j++){
    const v=Math.abs(f[j-1]-d[j-1]);if(n!==j+1&&((v^A[j])&7))continue feed;f.push(v);
   }
   for(let j=f.length;j<=h;j++)f.push(Math.abs(f[j-1]-d[j-1]));
   for(const [j,m] of wants)if((f[j]^A[j])&m)continue feed;
   out.set(String.fromCharCode(...f),f);
  }
  const hn=n>D+1;let B=hn?[...out].filter(([,f])=>f[D]>1):[];
  if(!fixed&&B.length){
   while(B.length){
    const q=pick(B,n,A,6,D);if(!q)break;
    const [j,m]=q;selected.push([n,j,m]);
    for(const [k,f] of out)if((f[j]^A[j])&m)out.delete(k);
    B=B.filter(([,f])=>!((f[j]^A[j])&m));
   }
  }
  if(B.length)hot.push([n,B.length]);
  if(!fixed&&out.size>limit){
   let j=6, m=(A[6]&1)?2:4, s=0;
   if(n>7)for(const f of out.values())s+=Number(Boolean((f[j]^A[j])&m));
   if(s){selected.push([n,j,m]);for(const [k,f] of out)if((f[j]^A[j])&m)out.delete(k);}
   while(out.size>limit){
    const b=pick(out,n,A,7,D);
    if(!b)break;
    const [j,m]=b;selected.push([n,j,m]);for(const [k,f] of out)if((f[j]^A[j])&m)out.delete(k);
   }
  }
  if(!out.size)throw Error("true tape lost");
  states=out;peak=Math.max(peak,states.size);
  if(peak>100000)return {aborted:n,peak,hot,selected};
 }
 return {peak,hot,selected};
}
function pick(states,n,A,lo,hi){
 const counts=new Int32Array(2*(D+1));
 for(const [,f] of states){
  for(let j=lo;j<=Math.min(hi,f.length-1);j++){
    if(j===n-1)continue;const x=f[j]^A[j];
    if(x&2)counts[2*j]++;if(x&4)counts[2*j+1]++;
  }
 }
 let k=0;for(let i=1;i<counts.length;i++)if(counts[i]>counts[k])k=i;
 return counts[k]?[k>>1,k&1?4:2]:null;
}

const x=scan(2500);
if(x.aborted||x.hot.length||x.selected.length!==476||x.peak!==2500)throw Error("wrong generator");
const B=new Map();
for(const [n,j,m] of x.selected){if(j===n-1||j<=5)throw Error("wrong address");if(!B.has(n))B.set(n,[]);B.get(n).push([j,m]);}
const y=scan(2500,N,B);
if(y.aborted||y.hot.length||y.peak!==2500)throw Error("fixed-bank verification");
console.log({bits:x.selected.length,sixth:x.selected.filter(([,j])=>j===6).length,peak:y.peak});

```
