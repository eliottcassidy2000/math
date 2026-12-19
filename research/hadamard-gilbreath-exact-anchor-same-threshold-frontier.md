# Even reading an endpoint exactly does not enlarge the finite threshold frontier

For the six-row and seven-row measured Gilbreath models, [the single upper-threshold frontier](./hadamard-gilbreath-all-8192-upper-threshold-sites.md) is also the **single exact-endpoint frontier**. Every excluded cut has a full color-compatible bad tape with precisely the measured endpoint, not just a smaller endpoint. An exact read, a larger wheel, and any other function of one excluded endpoint consequently do not help. Early cuts are handled by the previously published exact splice checks.

The late failure is even stronger: a single bad tape simultaneously rejoins the actual running mark and the exact shallow integer diagonal at **cut 1792**, in either model. Append the true source suffix. That one witness defeats any number of tests of reconstructed endpoints confined to cuts 1792 and later, even if all those endpoints are measured exactly. Cut 1791 is already individually indistinguishable, but its bad tape cannot match both mark and shallow integer state there. This is a statement about the specified finite measured colors and endpoint-only queries.

## Replace min-plus by Boolean sum transport

Use the same deep-to-shallow state projection as in the threshold audit. Attach a bitset of attainable half-gap sums instead of one minimum. Appending a half-gap u shifts that bitset by u, and merging equivalent integer states takes its union. The deep scan retains the bad-history flag through depth 86; the shallow scan carries only the bad sector. As before, first check shallow suffix viability by a Boolean backward pass; no cumulative sum is a condition of the suffix. On the second forward pass, union the exact costs at viable states and test the bit for the true sum. At a hard splice, restrict that bit test to the true shallow state as well. Only one layer of large sum bitsets is needed; the saved graph is shallow.

## Exact-mark replay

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

function row(H){
 let data=[], states=new Map([["",{d:[],b:false,c:1n}]]), dtab=[[]];
 for(let n=1;n<=N;n++) dtab.push(step(dtab[n-1],actual[n-1]).slice(0,H+1));
 for(let n=1;n<=87;n++){
  const next=new Map(),a=dtab[n];
  for(const {d,b,c} of states.values())for(let u=a[0]%8||8;u<=36;u+=8){
   const f=step(d,u);
   if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-a[j])&7)))continue;
   const w=b||f.at(-1)>1;
   if(n===87&&!w)continue;
   const g=n===87?f.slice(0,H+1):f,k=String.fromCharCode(...g)+(n<87&&w?"!":"");
   const mask=c<<BigInt(u);next.set(k,{d:g,b:w,c:mask|(next.get(k)?.c||0n)});
  }
  states=next;
 }
 const all=[],trans=[], layers=[];all[87]=new Set(states.keys());
 for(let n=88;n<=N;n++){
  const next=new Set(),links=new Map(),a=dtab[n];
  for(const key of all[n-1]){
   const old=[...key].map(x=>x.charCodeAt(0));let l=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(old,u).slice(0,H+1);if(f.some((v,j)=>j&&((v-a[j])&7)))continue;
    const k=String.fromCharCode(...f);l.push([k,u]);
    next.add(k);
   }
   if(l.length)links.set(key,l);
  }
  trans[n]=links;all[n]=next;
 }
 let possible=all[N], min=[], truth=0;
 const pref=[0];for(const u of actual)pref.push(pref.at(-1)+u);

 for(let n=N;n>=87;n--){
  layers[n]=possible;
  if(n>87)possible=new Set([...trans[n]].filter(([k,a])=>a.some(([x])=>possible.has(x))).map(([k])=>k));
 }
 let cur=new Map([...states].map(([k,{c}])=>[k,c]));
 for(let n=87;n<=N;n++){
  const k=BigInt(pref[n]);min[n]=[...cur].some(([z,v])=>layers[n].has(z)&&((v>>k)&1n))?1:0;
  if(n===N)break; const next=new Map();
  for(const [key,v] of cur)for(const [k,u] of trans[n+1].get(key)||[]){
   if(!layers[n+1].has(k))continue;
   next.set(k,(next.get(k)||0n)|(v<<BigInt(u)));
  }
  cur=next;
 }
 return min.slice(87);
}
const rows=[6,7].map(row);
for(const a of rows) for(let n=87;n<=N;n++){
 const bad = n>=1791||[204,1253,1671,1677,1683].includes(n);
 if(Boolean(a[n-87])!==bad)throw Error(n);
}
return rows.map(a=>({lateExactRejectsBad:a.filter(x=>!x).length}));
})());
```

To verify the shared late splice in the same replay, after computing the true-cost bit at cut n also test it in just `cur.get(String.fromCharCode(...dtab[n]))`. Its first hit is 1792, with all 6,401 cuts from 1792 to 8,192 hit.
