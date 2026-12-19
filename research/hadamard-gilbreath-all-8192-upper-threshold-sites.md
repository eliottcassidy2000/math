# Exact upper-threshold map through all 8,192 Gilbreath cuts

For six measured off-wall color rows, there are **1,757** endpoint locations at which one upper-threshold comparison certifies the full finite panel. For seven rows, there are **1,781**. The successful cut menus are

    six:   [29,1790] minus {204,1253,1671,1677,1683}
    seven: [ 5,1790] minus {204,1253,1671,1677,1683}

In both models none of the last 6,402 cuts works, even after giving the verifier all of the measured colors to the end of the panel. The five interior holes are real: at each, a genuinely full-length bad tape returns to the exact measured running mark. Choosing a stricter threshold would reject the measured tape itself. This result concerns upper-threshold comparisons, not general predicates on late marks.

## Exact transport

Fix the source residues, positivity, cap 36, and the off-wall observations through depth H=6 or 7. The [six-row reset](./hadamard-gilbreath-six-rows-one-later-threshold.md) proves every off-wall cell of row 86 is binary without arithmetic queries. Therefore a tape is bad exactly when one of its first 87 wall entries is nonbinary. After append 87 the bad flag never needs updating, and every remaining observed color is at depth at most H. The sufficient state now shrinks from the entire depth-86 integer diagonal to just its first H+1 entries.

First compute the minimum running half-gap sum of a bad history in each shallow state at append 87, keeping deep state and historical flag until the projection. Then propagate those minima by min-plus, while recording the small shallow transition graph. Work backward from the last append to mark shallow states that really have a full completion. For each late cut, take the smallest forwarded cost over precisely those backward-supported states. No choice of unrelated local minimizers is made: a minimizing prefix and a supported suffix concatenate at the very same integer state. The resulting minimum mark is 16 above the measured mark at every successful late cut, equal at the five temporary holes, and no greater from 1791 onward. At the final endpoint the minimal bad offsets are -544 and -400 respectively for six and seven rows.

For cuts before 87 use the [exact earliest-cut scans](https://github.com/eliottcassidy2000/math/blob/76fb5f7c6b5d15bd09ffb992b6f883fa5f02a555/research/gilbreath-single-upper-threshold-all-first-84-sites.md) and the same direct prefix computation through depth 86. Earlier failures preserve the true diagonal by splice. Successful early thresholds also follow by transporting the +16 excess forward across those early measured gaps, which are all their smallest positive representatives modulo 8.

The output is a finite conditional identifiability classification. It assumes the measured observations and does not establish the conjecture for infinitely many primes.

## Late-cut replay (JavaScript)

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
 let data=[], states=new Map([["",{d:[],b:false,c:0}]]), dtab=[[]];
 for(let n=1;n<=N;n++) dtab.push(step(dtab[n-1],actual[n-1]).slice(0,H+1));
 for(let n=1;n<=87;n++){
  const next=new Map(),a=dtab[n];
  for(const {d,b,c} of states.values())for(let u=a[0]%8||8;u<=36;u+=8){
   const f=step(d,u);
   if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-a[j])&7)))continue;
   const w=b||f.at(-1)>1;
   if(n===87&&!w)continue;
   const g=n===87?f.slice(0,H+1):f,k=String.fromCharCode(...g)+(n<87&&w?"!":"");
   if(!next.has(k)||next.get(k).c>c+u)next.set(k,{d:g,b:w,c:c+u});
  }
  states=next;
 }
 const all=[],trans=[];all[87]=new Map([...states].map(([k,{c}])=>[k,c]));
 for(let n=88;n<=N;n++){
  const next=new Map(),links=new Map(),a=dtab[n];
  for(const [key,cost] of all[n-1]){
   const old=[...key].map(x=>x.charCodeAt(0));let l=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(old,u).slice(0,H+1);if(f.some((v,j)=>j&&((v-a[j])&7)))continue;
    const k=String.fromCharCode(...f);l.push(k);
    if(!next.has(k)||next.get(k)>cost+u)next.set(k,cost+u);
   }
   if(l.length)links.set(key,l);
  }
  trans[n]=links;all[n]=next;
 }
 let possible=new Set(all[N].keys()), min=[], truth=0;
 const pref=[0];for(const u of actual)pref.push(pref.at(-1)+u);
 for(let n=N;n>=87;n--){
   let m=Infinity;
   for(const k of possible)m=Math.min(m,all[n].get(k));
   min[n]=2*(m-pref[n]);
   if(n>87)possible=new Set([...trans[n]].filter(([k,a])=>a.some(x=>possible.has(x))).map(([k])=>k));
 }
 return min.slice(87);
}
const rows=[6,7].map(row);
for(const a of rows){
  for(let n=87;n<=N;n++){
    const expect=n<=1790&&![204,1253,1671,1677,1683].includes(n);
    if((a[n-87]>0)!==expect||(expect&&a[n-87]!==16))throw Error(n);
  }
}
return rows.map(a=>({tested:a.length,successful:a.filter(x=>x>0).length,last:a.findLastIndex(x=>x>0)+87,end:a.at(-1)}));
})());
```
