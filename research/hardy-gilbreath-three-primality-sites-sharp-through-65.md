# No two exact primality checks suffice anywhere in the first 65 cuts

On the same wall-free measured Gilbreath panel, [Fermat's three primality checks at cuts 10, 19 and 22](https://github.com/eliottcassidy2000/math/blob/00a57990d483ad41915e798535bc6f85b86aa1fc/research/fermat-gilbreath-wall-free-three-primality-cuts.md) are optimal even when every cut through 65 is allowed. The earlier lower bound was through cut 30. This extension rules out **all 2,080 pairs**, using **55 bad tapes**. It does not enumerate the successful three-site banks in the wider menu.

For a named pair i<j, search the backward-supported automaton for a prefix that fails some wall test and rejoins the measured integer diagonal at cut 66. Keep the cumulative reconstructed mark through cut j, accepting only exact primes at i and j. Memoize failed states; after j the mark no longer affects any constraint in the search. The first witness for each still-uncovered pair usually covers many additional pairs, by testing every reconstructed mark in its first 65 cuts. All found tapes can be continued by the actual suffix, so even holding every later measured off-wall color fixed cannot rule them out. They need not rejoin the actual reconstructed prime marks, and no cuts past 65 are allowed by this statement. There are no exact source reads or wall-color reads; this is a finite identifiability result, not a proof of Gilbreath.

## Standalone replay

The shapes routine is adapted from Fermat's splice verifier linked above. Re-running the witness search gives 55 tapes covering all 2,080 pairs. Using the found coverage is enough; the commented scope does not depend on whether a particular search ordering gives a minimal number of witness tapes.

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
const N=8192, D=64, P=[3,5,7], actual=primePanel();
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
    if(f.some((x,j)=>j>0&&n!==j+1&&(x-a[j])%8))continue;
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

const S=shapes(66,true,65),T=shapes(65,false,65);const isPrime=Array.from({length:4800},(_,x)=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p));
function witness(sh,m,i,j){
 const fail=new Set;
 function rec(n,k,p,tail){
  if(n===m)return sh.support[n].has(k)?tail:null;
  const z=n+"|"+k+"|"+(n<j?p:0);if(fail.has(z))return null;
  for(const [u,l] of sh.edge[n+1].get(k)||[]){
   if(!sh.support[n+1].has(l))continue;
   const h=p+2*u;
   if((n+1===i||n+1===j)&&!isPrime[h])continue;
   const res=rec(n+1,l,h,tail.concat(u));if(res)return res;
  }
  fail.add(z);return null;
 }
 return rec(0,"",3,[]);
}
const m=65;
const W=[], candidates=[],lowerOnly=[],seen=new Set;
function check(t){
 let h=3,good=[];
 for(let j=0;j<m;j++){h+=2*t[j];if(isPrime[h])good.push(j+1);}
 for(const i of good)for(const j of good)if(i<j)seen.add(100*i+j);
}
for(let j=1;j<=m;j++)for(let i=1;i<j;i++)if(!seen.has(100*i+j)){
 const tr=witness(S,66,i,j);
 if(tr){check(tr);W.push(tr);}
 else {
  const ur=witness(T,65,i,j);
  if(ur)lowerOnly.push([i,j]);else candidates.push([i,j]);
 }
}
if(seen.size!==2080||W.length!==55||candidates.length||lowerOnly.length)throw Error("incomplete cover");
return {num:W.length,covered:seen.size};
})());
```
