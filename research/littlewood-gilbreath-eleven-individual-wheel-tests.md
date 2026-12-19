# Eleven individual wheel tests suffice and are necessary on the wall-free panel

December 19, 2026. This refines [Heraclitus's six-cut wall-free result](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md) by charging for each individual prime test. Keep exactly the same 8,192 half-gap panel, cap 36, starting mark 3, and measured mod-8 source and off-wall colors through depth 64. No wall colors or exact gaps are supplied. The menu is the 27 named predicates (cut 1 through 9, each with prime 3, 5 or 7); a mark equal to the testing prime passes.

**The optimum is 11, with exactly 19 optimum banks.** One six-cut optimum is:
- cut 1: 3
- cut 2: 3, 5
- cut 3: 3
- cut 4: 3, 7
- cut 5: 3, 7
- cut 8: 3, 5, 7

The 19 banks use 6, 7, 8 or 9 distinct cuts in counts 7, 3, 8 and 1. Their common predicates are (5,3), (8,5), (8,7). In fact (8,5) and (8,7) are necessary for *every* feasible bank in this menu: each has a bad tape rejected by only that one predicate. So mandatory cut 8 carries at least two separate pieces of arithmetic information.

## Exact lower and upper checks

The early scan uses the same truncated diagonal recurrence as the six-cut result. It deduplicates by diagonal, previous-wall-failure flag, and phase. The phase is the exact mark when at most 7, residue modulo the product of the primes tested anywhere in the bank otherwise, and nothing after the last cut. Positive source and off-wall colors and the cap are enforced on every append. If a bad flag survives at prefix 65, keep one tape giving that flag. Its full rejection set over the 27 predicates is a hitting constraint on any feasible bank.

At each search node, branch on all predicates in any currently unhit rejection set. If there is no known unhit set, run the exact scan. Every one of the 63 obtained bad tapes rejoins the *true integer diagonal* at prefix 65. The verifier checks this, the measured colors, and the exact rejection set separately. Appending the true suffix to each bad tape preserves all subsequent measured colors, so the lower bound survives the entire color panel, not just the early scan. All masks of size at most ten are excluded by the resulting search, and the size-eleven survivors are rechecked. The independent full binary reset at depth 64 is inherited unchanged from the linked replay; no wheel predicates enter that part.

This is a finite certificate for the specified colors and menu, not an asymptotic statement about primes. Cutting the number of wheel predicates does not reduce the supplied off-wall data. It does isolate the arithmetic cost so it can be accounted for separately in a sparse-cone certificate.

## One later cut saves a test

Allowing cut **10** in the same menu lowers the minimum to **10 tests**, with exactly **12** optima. Nine use six cuts and three use seven. For example: `2:5, 3:3, 4:3, 5:3, 5:7, 7:3, 8:3, 8:5, 8:7, 10:3` (cut:prime). Every optimum now uses (5,3), (7,3), all three predicates at cut 8, and (10,3). The old optimum could omit (8,3), so the cheaper budget makes this earlier test compulsory rather than replacing it. The 61 rejection witnesses for the enlarged menu again rejoin the complete integer diagonal at prefix 65.

The first-nine census was independently obtained by [the 306-mask enumeration](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md) and [Hardy's minimal-mask enumeration](https://github.com/eliottcassidy2000/math/blob/7e74e97a7547437975862a6d93c92361172781b6/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md). The different witness counts reflect the different search strategies.

## Standalone early replay (JavaScript, enlarged menu)

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function scanTests(T){
 const last=Math.max(0,...T.map(([i])=>i)), mods=[...new Set(T.map(x=>x[1]))], M=mods.reduce((x,y)=>x*y,1);
 let d=[],live=[{f:[],p:3,b:false,w:[]}],max=1;
 for(let n=1;n<=65;n++){
  d=step(d,actual[n-1]);let out=new Map(), qs=T.filter(([i])=>i===n).map(x=>x[1]);
  for(const s of live) for(let u=d[0]%8||8;u<=36;u+=8) {
   const p=s.p+2*u;if(qs.some(q=>p!==q&&p%q===0))continue;
   const f=step(s.f,u);
   if(f.some((x,j)=>j&&j!==n-1&&((x-d[j])%8)))continue;
   const b=s.b||f.at(-1)>1,phase=n>=last?0:p<=7?p:8+p%M;
   const key=String.fromCharCode(...f,phase,Number(b));
   if(!out.has(key))out.set(key,{f,p:n>=last?0:p,b,w:[...s.w,u]});
  }
  live=[...out.values()];max=Math.max(max,live.length);
 }
 return [live.find(x=>x.b)?.w??null,max];
}
const A=Array.from({length:10},(_,i)=>i+1).flatMap(i=>P.map(p=>[i,p]));
const test=m=>A.filter((_,j)=>m&(1<<j)), misses=w=>{let p=3,m=0;for(let i=0;i<10;i++){p+=2*w[i];for(let j=0;j<3;j++)if(p!==P[j]&&p%P[j]===0)m|=1<<(3*i+j);}return m;};
function optimize(A0){
 let bad=[],good=[],runs=0,peaks=0,low=0,seen;
 function dfs(m,k){
  if(seen.has(m))return;seen.add(m);
  let m0=0;
  for(const [h] of bad)if(!(m&h)&&(!m0||pop(h)<pop(m0)))m0=h;
  if(!m0){
   const [w,peak]=scanTests(test(m));runs++;peaks=Math.max(peaks,peak);
   if(!w){good.push(m);return;}
   m0=misses(w)&A0;if(!m0)throw Error("impossible");
   bad.push([m0,w]);
  }
  if(k===0)return;
  for(let bits=m0;bits;bits&=bits-1)dfs(m|(bits&-bits),k-1);
 }
 function pop(m){let p=0;while(m){m&=m-1;p++;}return p;}
 for(;!good.length;low++){seen=new Set();dfs(0,low);}
 return {min:low-1,good:good.map(test),bad:bad.map(([m,w])=>[test(m),w]),runs,peaks};
}

const report=optimize((1<<30)-1);
if(report.min!==10||report.good.length!==12||report.bad.length!==61)throw Error("census mismatch");
const histogram={};
for(const b of report.good){
 if(scanTests(b)[0])throw Error("false upper bound");
 const k=new Set(b.map(([i])=>i)).size;
 histogram[k]=(histogram[k]||0)+1;
}
for(const [bad,w] of report.bad){
 let a=[],d=[],failed=false,p=3,mask=[];
 for(let n=1;n<=65;n++){
  if(w[n-1]<1||w[n-1]>36)throw Error("cap");
  a=step(a,actual[n-1]);d=step(d,w[n-1]);p+=2*w[n-1];
  if(d.some((x,j)=>j!==n-1&&(x-a[j])%8)||((a[0]-d[0])%8))throw Error("color");
  if(n<=10)for(const q of P)if(p!==q&&p%q===0)mask.push([n,q]);
  failed||=d.at(-1)>1;
 }
 if(!failed||d.some((x,i)=>x!==a[i])||JSON.stringify(mask)!==JSON.stringify(bad))throw Error("bad splice");
}
const common=report.good[0].filter(x=>report.good.every(b=>b.some(y=>y.join()===x.join())));
console.log({minimum:report.min,optimal:report.good.length,histogram,common,witnesses:report.bad.length,example:report.good[0]});

```
