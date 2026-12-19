# Six measured rows and one later threshold certify the finite Gilbreath panel

Moving the arithmetic read from cut five to **cut 29** removes the seventh off-wall color row without adding any isolated color bits. Supply the source residues modulo 8, positivity, cap 36, and the measured off-wall residues modulo 8 at depths **1–6**. The only arithmetic query is **whether the 29th reconstructed endpoint is below 128**. It is 127 on the actual panel. No primality tests, exact endpoint reports, exact source gaps, wall colors, or further colors are requested.

- The exact minimum cut-29 endpoint among histories that can fail the wall by depth 86 while matching the given colors through append 87 is **143**. The single comparison rules out all those histories.
- Every earlier cut has a bad history with its mark exactly equal to the actual endpoint at that cut. Each such history rejoins the exact full depth-86 diagonal at append 87. The true suffix therefore preserves all the six supplied off-wall color rows, even on the full panel. This rules out a single query of any kind depending solely on one earlier endpoint in this measured model.
- In a separate scan, **six rows already give the off-wall reset at depth 86 without any arithmetic query**. It admits hot states at depths 83–85, but none at 86, with 197,086 peak live states. The entire depth-86 row is then binary by combining the two scans, and XOR gives every subsequent wall of the finite panel.

This tradeoff differs from both the [early threshold with seven colors](./hadamard-gilbreath-seven-rows-threshold-depth86.md) and [repairing that early threshold with one extra startup bit](https://github.com/eliottcassidy2000/math/blob/ce6889f08048aa20d7b643aadf6b96a5d922bf8a/research/euler-gilbreath-upper-threshold-one-row-seven-bit.md). It is a finite statement relying on measured inputs, not an assertion about the infinite prime sequence.

## Startup and splice replay

The backward support of the flagged bad states is computed first. The forward pass keeps a bitset of the attainable cumulative half-gap sums on paths inside that support. This uses the full integer diagonal, not just its residues, as the state. In the splice case the terminal support additionally demands exact equality with the measured diagonal. Passing through a fixed cut measures the bitset minimum there without changing which later choices are allowed.

```js
console.log((() => {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=86, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function shapes(end,splice,m){
 const symbol=String.fromCharCode(40);
 const key=(f,b)=>String.fromCharCode(...f)+(b?symbol:"");
 const live=[new Map([[key([],false),{d:[],b:false}]])], edge=[null];
 let a=[];
 for(let n=1;n<=end;n++){
  a=step(a,actual[n-1]);const dest=new Map(), to=new Map();
  for(const [k,{d,b}] of live[n-1]) {
   const g=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((x,j)=>j>0&&j<=6&&n!==j+1&&(x-a[j])%8))continue;
    const c=b||(n<=D+1&&f.at(-1)>1),l=key(f,c);
    if(!dest.has(l))dest.set(l,{d:f,b:c});g.push([u,l]);
   }
   if(g.length)to.set(k,g);
  }
  edge.push(to);live.push(dest);
 }
 let good=new Set([...live[end]].filter(([k,{d,b}])=>b&&(!splice||d.every((u,j)=>u===a[j]))).map(([k])=>k));
 const support=[];support[end]=good;
 for(let n=end;n>0;n--){
  const prev=new Set();
  for(const [k,links] of edge[n]) if(links.some(([,l])=>good.has(l))) prev.add(k);
  good=prev;support[n-1]=good;
 }
 return {good:support[m],edge,support};
}



function report(end,splice,color=64){
 const H=shapes(end,splice,end), S=new Map([["",1n]]);
 let states=S, out=[], truth=0;
 for(let n=1;n<=end;n++){
  const next=new Map();let mass=0n;truth+=actual[n-1];
  for(const [k,mask] of states)for(const [u,l] of H.edge[n].get(k)||[]){
   if(!H.support[n].has(l))continue;
   const m=mask<<BigInt(u);mass|=m;next.set(l,(next.get(l)||0n)|m);
  }
  states=next;let lo=0;
  while(mass&&!(mass&1n)){mass>>=1n;lo++}
  out.push([n,3+2*truth,2*(lo-truth)]);
 }
 return out;
}
const a=report(87,false), w=report(87,true);
if(a[28][1]!==127||a[28][2]!==16||w.slice(0,28).some(x=>x[2]!==0))throw Error("threshold frontier");
return {working:a[28],earlierExactSplices:w.slice(0,28).length};})());
```

## Independent bulk replay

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
 for(let j=83;j<=depth&&j<n-1;j++)if(f[j]>1&&!witness[j])witness[j]=[n,f[j]];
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


const t=sparse(8192,(_n,j)=>j<=6,{},false,86);
if (JSON.stringify(t.witness.slice(83))!=="[[358,2],[358,2],[358,2],null]"||t.peak!==197086) throw Error("reset");
console.log({depth:86,peak:t.peak});
```
