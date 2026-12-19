# Sharp ten-to-thirteen color-row frontier for a whole Gilbreath reset

On the measured 8,192-half-gap panel starting at prime 3, **ten off-wall color rows and eleven individual wheel tests** suffice to certify the whole wall and the entire binary row at depth 83. This cuts the [thirteen-row, eight-test witness](https://github.com/eliottcassidy2000/math/blob/dca50c63cf336d55362fcca71c92c674c5b67464/research/gilbreath-eight-tests-thirteen-rows-binary-reset.md) by three full measured rows, at the cost of three more small-prime predicates. No measured wall values, exact gaps, extra anchors or deeper colors are used. Source mod-8 residues, cap 36, and initial prime 3 are supplied.

The permissible tests are primes 3,5,7 at cuts 1–13:

| Supplied off-wall rows | Minimum wheel tests | Banks certifying the full panel |
| ---: | ---: | ---: |
| 9 or fewer | Impossible with all 39 | 0 |
| 10 | 11 | 10 |
| 11 | 11 | 10 |
| 12 | 10 | 3 |
| 13 | 8 | 1 |

For the ten-row case, one optimal bank lists these tests by cut: **4: 3,5; 5: 3; 7: 3; 8: 5,7; 9: 7; 11: 5,7; 12: 3; 13: 5**. Its prefix scan peaks at 2,258 states. The off-wall reset needs none of the wheel tests: it is already forced by the ten supplied color rows. In each case the startup scan runs through append 84 and the untested bulk scan proves all off-wall entries at depth 83 are binary. The full binary row then handles every later wall height by XOR.

## Matching lower bounds

Enumerate bad flagged histories at append 65, recording each history's entire mask of wheel rejections. For each observed mask, the separate splice search finds a representative with exactly the measured right diagonal at append 66. Such a tape continues to the end with all deeper supplied off-wall colors and the same prefix failure. This makes the early-wall hitting-set minima lower bounds for the **full** certificate. The counts of distinct masks at supplied depths 9 through 13 are 1,929, 1,058, 1,058, 655, and 414. At depth 9 the zero mask survives: even using every available predicate cannot repair it. The same witness works with fewer supplied colors. Testing every optimal bank in the full startup scan and the independent reset scan gives matching upper bounds. This is a finite observation result, not a proof of Gilbreath's conjecture.

```js
const z=(()=>{
function budgets(H,C,ps){function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const D=64, P=ps, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const dat=[[]];for(let i=0;i<66;i++)dat.push(step(dat.at(-1),actual[i]));
function legal(f,n){return f.every((x,j)=>j===0||j>H||n===j+1||((x-dat[n][j])&7)===0);}
function hist(p,n){let m=0n;for(let j=0;j<P.length;j++)if(p!==P[j]&&p%P[j]===0)m|=1n<<BigInt(P.length*(n-1)+j);return m;}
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
 if(n===C){
  const a=tail(n,d,bad,false);if(a===null)return;early.add(m);
  if(!splice.has(m)){const b=tail(n,d,bad,true);if(b!==null)splice.set(m,[...prefix,...b]);}
  return;
 }
 for(let u=dat[n+1][0]&7||8;u<=36;u+=8){
  let f=step(d,u);if(!legal(f,n+1))continue;
  prefix.push(u);const q=p+2*u;rec(n+1,f,q,bad||f.at(-1)>1,m|hist(q,n+1));prefix.pop();
 }
}
rec(0,[],3,false,0n);
const weight=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function mins(iter){const a=[...iter].sort((a,b)=>weight(a)-weight(b)||(a<b?-1:a>b?1:0)),out=[];for(const m of a)if(!out.some(x=>(x&m)===x))out.push(m);return out;}
function opt(masks){
 let best=P.length*C+1,opts=new Set(),visited=new Set();
 function go(s){
  if(visited.has(s))return;visited.add(s);
  const k=weight(s);if(k>best)return;
  const m=masks.find(m=>!(s&m));
  if(m===undefined){if(k<best){opts.clear();best=k;}opts.add(s);return;}
  if(k===best)return;
  for(let j=0;j<P.length*C;j++)if(m&(1n<<BigInt(j)))go(s|(1n<<BigInt(j)));
 }
 go(0n);return {best,opts:[...opts].sort((a,b)=>a<b?-1:a>b?1:0)};
}
const lo=mins(splice.keys()), hi=mins(early),a=opt(lo),b=opt(hi);
return {early:early.size,splice:splice.size,lo,hi,a,b};}
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,D=83,actual=primePanel();
let H=13,bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}
function scan(K,screen){
 let data=[], live=[{d:[],mark:3,bad:false}], peak=1, off=0;
 for(let n=1;n<=K;n++){
  data=step(data,actual[n-1],H);const next=new Map();
  for(const {d,mark,bad} of live)for(let u=(data[0]&7)||8;u<=36;u+=8){
   const p=mark+2*u;
   if(screen&&bank.get(n)?.some(q=>p!==q&&p%q===0))continue;
   const f=step(d,u,D);
   if(f.some((x,j)=>j>0&&j<=H&&n!==j+1&&((x-data[j])&7)))continue;
   const danger=screen&&(bad||f.at(-1)>1);
   if(n>D+1)off=Math.max(off,f[D]);
   const phase=screen&&n<13?(p<=7?p:8+p%105):0;
   const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
   if(!next.has(key))next.set(key,{d:f,mark:phase?p:0,bad:danger});
  }
  live=[...next.values()];if(!live.length)throw Error("empty frontier");
  peak=Math.max(peak,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,peak,off};
}

const test=[];
for(const h of [9,10,11,12,13]){
 const z=budgets(h,13,[3,5,7]);H=h;
 if(z.early!==z.splice||z.lo.join()!==z.hi.join()||z.a.opts.join()!==z.b.opts.join())throw Error("splice");
 let pass=0,off=-1;
 if(z.a.opts.length){
  const q=[3,5,7];
  for(const key of z.a.opts){
   bank=new Map(Array.from({length:13},(_,n)=>[n+1,q.filter((p,j)=>key&(1n<<BigInt(3*n+j)))]).filter(x=>x[1].length));
   if(scan(84,true).bad===0)pass++;
  }
  off=scan(N,false).off;
 }
 test.push([h,z.early,z.a.best,z.a.opts.length,pass,off]);
}
return test;
})();
if(JSON.stringify(z)!=="[[9,1929,40,0,0,-1],[10,1058,11,10,10,1],[11,1058,11,10,10,1],[12,655,10,3,3,1],[13,414,8,1,1,1]]")throw Error(JSON.stringify(z));
console.log(z);
```
