# Seven color rows plus one threshold: binary reset at 86

The [one-upper-bit Gilbreath certificate](https://github.com/eliottcassidy2000/math/blob/d7d9408cbfc2f941c2c34be798e714842774d9de/research/hadamard-gilbreath-one-upper-bit-no-primality.md) can drop its eighth measured row by moving the reset from depth 83 to **depth 86**. Keep positivity, cap 36, source residues modulo 8, and measured off-wall residues modulo 8 through depth **seven** only. Keep the same comparison at cut five: the reconstructed endpoint is below 32. On the panel its actual value is 17. No primality checks, wall colors, further off-wall colors, or exact gaps are requested.

- Extend the exact flagged-wall scan from append 84 through append 87. Minimum cut-five endpoint among bad histories is **33**, so the upper-bound bit clears the wall through 86.
- Extend the independent wheel-free scan on all 8,192 gaps. At append 358 a locally legal prefix still permits value 2 at depths 83, 84 and 85 (the columns are different). At depth 86 there is no off-wall value above one, anywhere on the panel. This is a forward-scan finding: the earlier prefixes are not asserted to survive the full panel.
- Thus row 86 is binary at every position; XOR gives every remaining row. The proof is finite and uses measured residues, not consequences of the primality of an infinite source tape.

For the fixed cut-five oracle and exact-state method, six measured rows are insufficient for this conclusion: the prefix replay finds a bad tape matching the actual cut-five mark and rejoining the exact depth-86 diagonal at append 87. The actual suffix then matches every subsequent supplied color while retaining the earlier bad history. This does not rule out a six-row certificate with a different arithmetic query.

## Replay: startup and the exact splice obstruction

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

function prefix(H,cut,splice) {
 let data=[], states=new Map([["", {d:[],bad:false,cost:0}]]);
 for(let n=1;n<=87;n++){
  data=step(data,actual[n-1]);const next=new Map();
  for(const {d,bad,cost} of states.values())
   for(let u=data[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-data[j])&7)))continue;
    const b=bad||f.at(-1)>1,k=String.fromCharCode(...f)+(b?"!":"");
    const w=cost+(n<=cut?2*u:0);
    if(!next.has(k)||next.get(k).cost>w)next.set(k,{d:f,bad:b,cost:w});
   }
  states=next;
 }
 let answer=Infinity;
 for(const {d,bad,cost} of states.values())
  if(bad&&(!splice||d.every((u,j)=>u===data[j])))answer=Math.min(answer,3+cost);
 return answer;
}
const check=[[7,5,false,33],[6,5,true,17]];
for(const [H,cut,s,w] of check){
 const v=prefix(H,cut,s);if(v!==w)throw Error([H,cut,s,v,w]);console.log({H,cut,s,v});
}
})());
```

## Replay: separate off-wall reset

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


const t=sparse(8192,(_n,j)=>j<=7,{},false,86);
const hot=t.witness.slice(83,87);
if(JSON.stringify(hot)!=="[[358,2],[358,2],[358,2],null]")throw Error(JSON.stringify(hot));
console.log({peak:t.peak,hot});
```
