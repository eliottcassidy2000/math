# Exact one-erasure budget for Gilbreath's individual off-wall reads

The [linear-packet lane](https://github.com/eliottcassidy2000/math/blob/1b19d38f0f96840ca41fbb6f6d4fbe2b562b5729/research/gauss-gilbreath-linear-packets-on-sparse-off-wall-frontiers.md) can append an XOR to guard against a flagged erasure. If every observation must instead be one individual off-wall bit, the minimum is **33,071 reads** on the same 8,192-gap panel, of which **405** are in the first 65 cuts. This is 995 fewer than reading the entire 17,033-coordinate bank twice. Exactly **855** cuts require a repeated physical bit address under this model; they contain **1,079** distinct singleton mismatch masks. The other cuts can use entirely distinct addresses if cost is unrestricted. The claim is about preserving the full-color successor frontier at each cut without wall or depth-64 reads, not arbitrary offline certificates. Source residues and the eight wheel predicates are exact. A flagged erasure is a missing reply, not a wrong one.

## Optimization

A wrong successor that disagrees at coordinates M is rejected after any one flagged erasure iff the bank hits M at least twice, counting repetitions. Reduce to inclusion-minimal disagreement masks. Encode each available coordinate by the set of masks it hits; if one such set is contained in another, replace that coordinate by the other in any bank. Repetition is allowed, so this does not compromise an upper bound or change optimum. At a state with demands 1 or 2, select any still-demanding mask and branch on each undominated coordinate hitting it. Paying for a coordinate reduces each demand it hits by one. Memoizing the two sets of outstanding demands gives an exact finite optimum, cut by cut. The program also checks the produced banks against every original mismatch. All successors in the true frontier match all chosen coordinates, so induction gives the same frontier even with one erased bit at every cut. Thus the existing eight-predicate startup and independent reset proof compose without alteration. A singleton mask forces its lone coordinate twice; without a singleton, reading every available coordinate once always works.

The same cover mechanism explains why the [wheel erasure bank through cut 12](https://github.com/eliottcassidy2000/math/blob/88157eeb9437d57b360c790b9f614fc05c5b1cfc/research/cauchy-gilbreath-wheel-one-erasure-twenty-predicates.md) can dispense with repeats: expanding a menu can remove a singleton cause of mandatory rereads. Its predicates are different and its budget is not included here. Neither result proves an infinite Gilbreath bound.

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
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function cutColors(D,base=15,strategy="left",collect=false) {
 const source=actual, N=source.length, K=65;
 let live=[[]], A=[], counts=Array(D+1).fill(0), greatest=0, first64=0, banks=[], rowmax=0;
 for(let n=1;n<=N;n++){
   A=step(A,source[n-1]).slice(0,D+1);
   const h=A.length-1, keep=new Map(), masks=new Set();
   const limit=Math.min(h,base);
   for(const d of live)for(let u=A[0]%8||8;u<=36;u+=8){
     const f=[u];let m=0n, ok=true;
     for(let j=1;j<=h;j++){
       const v=Math.abs(f[j-1]-d[j-1]);f.push(v);
       if(n!==j+1 && (v-A[j])%8){
         if(j<=limit){ok=false;break;}
         const e=v^A[j]; if(e&2)m|=1n<<BigInt(2*j-2); if(e&4)m|=1n<<BigInt(2*j-1);
       }
     }
     if(!ok)continue;
     if(m) masks.add(m);
     else keep.set(String.fromCharCode(...f), f);
   }
   if(!keep.size)throw Error("no live states");
   live=[...keep.values()];greatest=Math.max(greatest,live.length);
   if(n>=D+1)for(const f of live)rowmax=Math.max(rowmax,n===D+1?1:f[D]);
   for(let j=1;j<=limit;j++)if(n!==j+1)counts[j]+=2;
   // Keep a cell iff it hits an unhit discarded successor. The order is free.
   let todo=[...masks],chosen=[]; if(strategy==='collect'){banks.push(todo);continue;}
   if(strategy==="optimal"){
     const memo=new Map();
     const solve=raw=>{
       if(!raw.length)return [];
       raw.sort((a,b)=>pop(a)-pop(b)|| (a<b?-1:a>b?1:0));
       const ts=[];for(const m of raw)if(!ts.some(b=>(m&b)===b))ts.push(m);
       const key=ts.join(",");if(memo.has(key))return memo.get(key);
       let m=ts[0],best=null;
       while(m){const b=m&-m;m-=b;const r=[bitindex(b)+1,...solve(ts.filter(w=>!(w&b)))];if(!best||r.length<best.length)best=r;}
       memo.set(key,best);return best;
     };
     chosen=solve(todo);todo=[];
   }else if(strategy==="greedy"){
     while(todo.length){
       const hits=Array(D).fill(0);
       for(const m of todo){let z=m;while(z){const b=z&-z;hits[bitindex(b)]++;z-=b;}}
       let j=hits.indexOf(Math.max(...hits)),b=1n<<BigInt(j);
       if(!hits[j])throw Error("no hit");
       todo=todo.filter(m=>!(m&b));chosen.push(j+1);
     }
   }else{
     const order=Array.from({length:h-limit},(_,i)=>limit+1+i);if(strategy==="right")order.reverse();
     for(const j of order){const b=1n<<BigInt(j-1);const rem=todo.filter(m=>!(m&b));if(rem.length<todo.length){chosen.push(j);todo=rem;}}
   }
   if(todo.length) throw Error("unhit");
   for(const j of chosen)counts[1+((j-1)>>1)]++;
   if(collect)banks.push(chosen);
 }
 return {rowmax,greatest,counts,late:counts.slice(base+1).reduce((a,b)=>a+b,0),total:counts.reduce((a,b)=>a+b,0),banks};
}
const bitindex=(b)=>b.toString(2).length-1;

function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}


function mc(raw){
 const xs=[...new Set(raw)].sort((a,b)=>pop(a)-pop(b) || (a<b?-1:a>b?1:0));
 const minimal=[];for(const m of xs){if(!m)throw Error("zero");if(!minimal.some(n=>(m&n)===n))minimal.push(m);}
 if(!minimal.length)return {pick:[],forced:0,states:0};
 let bits=minimal.reduce((a,b)=>a|b,0n),cand=[];
 while(bits){const b=bits&-bits;bits-=b;let c=0n;
 for(let i=0;i<minimal.length;i++)if(minimal[i]&b)c|=1n<<BigInt(i);
 cand.push([b,c]);}
 const F=cand.filter(([b,c],i)=>!cand.some(([bb,cc],j)=>(j<i||c!==cc)&&(c&cc)===c));
 const options=minimal.map((m)=>F.filter(([b])=>b&m));
 let memo=new Map();
 const full=(1n<<BigInt(minimal.length))-1n;
 function opt(once,twice){
  if(once===0n)return [];
  const key=String(once)+";"+String(twice);if(memo.has(key))return memo.get(key);
  let opts=null;
  let k=twice||once;
  for(let i=0;i<options.length;i++)if(k&(1n<<BigInt(i)))if(opts===null||options[i].length<opts.length)opts=options[i];
  let best=null;
  for(const [b,c] of opts){const r=[b,...opt((once&~c)|(twice&c),twice&~c)];if(!best||r.length<best.length)best=r;}
  memo.set(key,best);return best;
 }
 const pick=opt(full,full);
 if(xs.some(x=>pick.filter(b=>b&x).length<2))throw Error("not a multicover");
 return {pick,forced:minimal.filter(x=>pop(x)==1).length,states:memo.size};
}

const B=(1n<<126n)-1n, masks=cutColors(64,0,"collect",true).banks;
const choices=masks.map(a=>mc(a.map(x=>x&B)));
let minimum=0, required=0, sites=0, early=0;
for(let i=0;i<N;i++){
  const r=choices[i];minimum+=r.pick.length;required+=r.forced;sites+=Number(r.forced>0);if(i<65)early+=r.pick.length;
}
if(minimum!==33071||required!==1079||sites!==855||early!==405)throw Error("wrong optimum");
console.log({minimum,required,sites,early});

```
