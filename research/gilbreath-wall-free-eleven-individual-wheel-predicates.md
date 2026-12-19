# Eleven individual wheel tests suffice for the wall-free Gilbreath panel

[The six-cut wall-free result](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md) prices each cut as a bundle of three divisibility tests. When testing one prime at one cut counts as one predicate, the **exact minimum is 11, with 19 optimal banks**. Seven of those banks use exactly six cuts; the other twelve use more. Both the mod-5 and mod-7 tests at cut 8 are individually mandatory, whereas the mod-3 test there is not.

A minimum bank, on the original six cuts:

| Cut | Primes tested |
| --- | --- |
| 1 | 3 |
| 2 | 3, 5 |
| 3 | 3 |
| 4 | 3, 7 |
| 5 | 3, 7 |
| 8 | 3, 5, 7 |

The observation model is unchanged: the first 8,192 half-gaps from starting prime 3, positive cap 36, measured source and off-wall residues modulo 8 through row 64, no exact gap reads or measured positive-depth wall colors. The available tests are the 27 (cut, prime) pairs from cuts 1–9 and primes 3,5,7. The single-test exception for equality with the testing prime is retained. The off-wall binary reset at depth 64 is independent of these tests, as in the linked result.

## Why this is an exact lower bound

Enumerate all legal prefixes through cut 9, carrying the right diagonal, exact reconstructed mark, whether the wall has failed, and a 27-bit mask listing exactly which predicates reject the prefix. For each prefix, a memoized continuation search asks whether it extends through cut 65 with a bad wall. The phase is unnecessary after cut 9. This yields **306 distinct masks**: a proposed bank fails the prefix test exactly when it avoids one of these masks.

For the full-panel lower bound, confirm the very same 306 masks have explicit bad representatives that meet the true right diagonal at cut 66. The unchanged measured suffix can be spliced after this exact diagonal merger, so no later given colors can distinguish these bad representatives. Equality of the two mask families means that the early test is exact even against the full supplied panel. The masks reduce to an antichain of 79 after deleting strict supersets. Selecting predicates is now a hitting-set problem; branch on any unhit mask and try each of its bits, keeping all ties. Singletons certify both mandatory cut-8 predicates. The count and the lower bound pertain to this finite observation model, not to prime gaps without supplied colors.

## Standalone replay

Bit `3*(cut-1)+j` denotes prime `[3,5,7][j]`. The continuation check constructs witnesses by exact arithmetic rather than inferring them from the six-cut optimization.

```js
const z=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const D=64, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const dat=[[]];for(let i=0;i<66;i++)dat.push(step(dat.at(-1),actual[i]));
function legal(f,n){return f.every((x,j)=>j===0||n===j+1||((x-dat[n][j])&7)===0);}
function hist(p,n){let m=0;for(let j=0;j<3;j++)if(p!==P[j]&&p%P[j]===0)m|=1<<(3*(n-1)+j);return m;}
const M=new Map(),hard=new Map(),early=new Set(),splice=new Map(),prefix=[];
function tail(n,d,bad,rejoin){
 if(n===(rejoin?66:65))return bad&&(!rejoin||d.every((u,i)=>u===dat[66][i]))?[]:null;
 let mp=rejoin?hard:M,key=n+":"+Number(bad)+":"+String.fromCharCode(...d);
 if(mp.has(key))return mp.get(key);
 let out=null;
 for(let u=dat[n+1][0]&7||8;u<=36;u+=8){
  let f=step(d,u);if(!legal(f,n+1))continue;
  let q=tail(n+1,f,bad||((n<65)&&f.at(-1)>1),rejoin);
  if(q!==null){out=[u,...q];break;}
 }
 mp.set(key,out);return out;
}
function rec(n,d,p,bad,m){
 if(n===9){
  const a=tail(n,d,bad,false);if(a===null)return;early.add(m);
  if(!splice.has(m)){const b=tail(n,d,bad,true);if(b!==null)splice.set(m,[...prefix,...b]);}
  return;
 }
 for(let u=dat[n+1][0]&7||8;u<=36;u+=8){
  let f=step(d,u);if(!legal(f,n+1))continue;
  prefix.push(u);const q=p+2*u;rec(n+1,f,q,bad||f.at(-1)>1,m|hist(q,n+1));prefix.pop();
 }
}
rec(0,[],3,false,0);
const weight=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function mins(iter){const a=[...iter].sort((a,b)=>weight(a)-weight(b)||a-b),out=[];for(const m of a)if(!out.some(x=>(x&m)===x))out.push(m);return out;}
function opt(masks){
 let best=28,opts=new Set(),visited=new Set();
 function go(s){
  if(visited.has(s))return;visited.add(s);
  const k=weight(s);if(k>best)return;
  const m=masks.find(m=>!(s&m));
  if(m===undefined){if(k<best){opts.clear();best=k;}opts.add(s);return;}
  if(k===best)return;
  for(let j=0;j<27;j++)if(m&(1<<j))go(s|(1<<j));
 }
 go(0);return {best,opts:[...opts].sort((a,b)=>a-b)};
}
const lo=mins(splice.keys()), hi=mins(early),a=opt(lo),b=opt(hi);
return {early:early.size,splice:splice.size,mem:[M.size,hard.size],lo,hi,a,b,witnesses:lo.map(m=>[m,splice.get(m)])};
})();
if(z.early!==306||z.splice!==306||z.lo.length!==79||
   z.lo.join()!==z.hi.join()||z.a.best!==11||z.b.best!==11||
   z.a.opts.join()!=="14703193,14711369,29383257,29413977,29512281,46453329,46453569,46461505,48623632,48623680,48623744,48624128,96490073,96752201,96997977,113529417,113562177,114037569,115724800"||z.a.opts.join()!==z.b.opts.join()||
   z.a.opts.filter(b=>{let n=0;for(let i=0;i<9;i++)if((b>>(3*i))&7)n++;return n===6;}).length!==7||
   !z.lo.includes(4194304)||!z.lo.includes(8388608))throw Error("unexpected frontier");
console.log({badMasks:z.early,minimal:z.lo.length,optimal:z.a});
```
