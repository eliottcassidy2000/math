# Gilbreath: exact sparse off-wall bit bank with eleven early wheel tests

On the 8192 prime half-gap panel, the finite certificate uses the source residues mod 8, positive cap 36, starting mark 3, eleven divisibility predicates, and **20,854 individual off-wall bits**. No positive-depth wall color, exact gap, or other prime anchor is supplied. The binary reset is proved at depth 64 without measuring any depth-64 cells. If full colors through row 15 are kept, all colors beyond row 15 can instead be replaced by the early triangle (1,176 mod-8 colors) and **2,493 individual bits** outside that early triangle. The early triangle ends after source cut 65. In the 20,854 figure its 2,016 colors already count as 4,032 bits. All off-wall parity bits are implied by source parity, since absolute difference reduces to XOR, so a full mod-8 color costs two additional bits.

## How to choose the bits

At each right-diagonal update branch on the capped source residue. For each successor that fails the full-color reference test, form its nonempty mask of disagreeing bits after all mandatory reads. A small minimum hitting set of these masks preserves exactly the reference successor frontier; a mask contained in another makes the other redundant. Branch on each bit of a shortest remaining mask to compute the exact minimum at that cut. The sum is sharp **only for preserving the reference frontier at every cut with the mandatory reads fixed**, not for all possible sparse certificates. There is no need to maintain the full-color frontier in the sparse-only verifier. For an arbitrary compatible candidate, exact agreement of the two frontiers follows by induction. The bank locations are a fixed published observation schedule, not charged as data bits; finding that schedule here uses the full archive. An implementation can export the banks plus their measured bits independently of the proof of optimality.

For the early wall, use the [eleven-predicate cut bank](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md) on the full first-65 prefix off-wall triangle. It leaves 12 exact terminal diagonals and none carries a past wall failure. Separately, the reset scan uses no wheel and reads only the sparse bank and the mandatory colors. Its maximum off-wall depth-64 value is 1. The omitted wall slot was handled by the prefix test. Binary closure then gives the rest of the finite leading wall. This is not a proof for arbitrary prime prefixes.

The construction combines the [last-hot cone merger](https://github.com/eliottcassidy2000/abstract-structures/blob/7b76976/abstract-concepts/gilbreath-local-cone-deadlines-overlap-gluing.md) distinction between local and global commitments, [max-plus causal envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/2cc6318/abstract-concepts/disjoint-causal-cones-max-plus-envelope.md) (here keeping alternatives exact rather than mixing incompatible endpoints), and the [dyadic staircase comparison code](https://github.com/eliottcassidy2000/abstract-structures/blob/188ca09/abstract-concepts/dyadic-staircase-comparison-bank-tensor-code.md) observation that a comparison address is not itself the sign. Here the decisive addresses hit bad *successors*, not bad cells considered in isolation.

## Exact replay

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
   const limit=n<=K?h:Math.min(h,base);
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
   let todo=[...masks],chosen=[];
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

const wheel={1:[3],2:[3,5],3:[3],4:[3,7],5:[3,7],8:[3,5,7]};
function earlyEleven(){
 let A=[],live=[{d:[],p:3,bad:false}];
 for(let n=1;n<=65;n++){
   A=step(A,actual[n-1]);const next=new Map();
   for(const {d,p,bad} of live)for(let u=A[0]%8||8;u<=36;u+=8){
      const q=p+2*u;if(wheel[n]?.some(r=>q!==r&&q%r===0))continue;
      const f=step(d,u);if(f.some((x,j)=>j&&n!==j+1&&(x-A[j])%8))continue;
      const b=bad||f.at(-1)>1, mark=n<8?q:0;
      next.set(String.fromCharCode(...f)+'|'+mark+'|'+(+b),{d:f,p:mark,bad:b});
   }
   live=[...next.values()];if(!live.length)throw Error("empty");
 }
 if(live.some(s=>s.bad))throw Error("wall failed");
 return live.length;
}
function sparseOnly(base,banks,bitMode){
 let A=[], live=[[]], reset=0,peak=0;
 for(let n=1;n<=N;n++){
   A=step(A,actual[n-1]);const last=n<=65?A.length-1:Math.min(base,A.length-1);
   // The verifier gets only this packet. Parity is implicit in the source.
   const packet=[A[0]&7];
   const checks=[];
   for(let j=1;j<=last;j++)if(n!==j+1)checks.push([j,7,A[j]&7]);
   for(const k of banks[n-1]){
     const j=bitMode?1+((k-1)>>1):k, b=bitMode?((k&1)?2:4):7;
     if(n===j+1)throw Error("measured wall");
     checks.push([j,b,A[j]&b]);
   }
   const next=new Map();
   for(const d of live)for(let u=packet[0]||8;u<=36;u+=8){
      const f=step(d,u);
      if(!checks.every(([j,b,c])=>(f[j]&b)===c))continue;
      next.set(String.fromCharCode(...f),f);
      if(n>65)reset=Math.max(reset,f[64]);
   }
   live=[...next.values()];peak=Math.max(peak,live.length);
   if(!live.length)throw Error("empty");
 }
 if(reset!==1||peak!==8556)throw Error("reset mismatch");
 return {reset,peak};
}

const out=cutColors(64,0,"optimal",true);
const other=cutColors(64,15,"optimal",true);
if(out.total!==20854 || other.late!==2493 || earlyEleven()!==12)throw Error("bank mismatch");
console.log({sparse:sparseOnly(0,out.banks,true),basal:sparseOnly(15,other.banks,true)});

```

## Joint startup refinement: 17,033 bits and ten wheel tests

The sparse reset bank can remove the full early triangle too. Its unphased transition test rejects every wrong-color successor of every valid frontier diagonal, not just the ones originating on a particular wheel phase. Adding the phase and the historical failure flag does not change a successor's color mismatch mask. The same sparse bank therefore also proves the early wall with [Littlewood's ten-test bank through cut 10](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md). The joint bank uses **17,033 additional off-wall bits** of which **211** fall in cuts 1–65. The reset still uses no wheel and no depth-64 reads. No full row of off-wall colors is supplied. This is a global certificate for that finite panel, not a global theorem or a minimum among other certificate models.

A standalone replay of the tightened version follows.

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
   let todo=[...masks],chosen=[];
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

const wheel={2:[5],3:[3],4:[3],5:[3,7],7:[3],8:[3,5,7],10:[3]};
function earlyTen(banks){
 let A=[],live=[{d:[],p:3,bad:false}];
 for(let n=1;n<=65;n++){
   A=step(A,actual[n-1]);const next=new Map();
   for(const {d,p,bad} of live)for(let u=A[0]%8||8;u<=36;u+=8){
      const q=p+2*u;if(wheel[n]?.some(r=>q!==r&&q%r===0))continue;
      const f=step(d,u);if(banks[n-1].some(k=>{const j=1+((k-1)>>1),b=(k&1)?2:4;return (f[j]^A[j])&b;}))continue;
      const b=bad||f.at(-1)>1, mark=n<10?q:0;
      next.set(String.fromCharCode(...f)+'|'+mark+'|'+(+b),{d:f,p:mark,bad:b});
   }
   live=[...next.values()];if(!live.length)throw Error("empty");
 }
 if(live.some(s=>s.bad))throw Error("wall failed");
 return live.length;
}
function sparseOnly(base,banks,bitMode){
 let A=[], live=[[]], reset=0,peak=0;
 for(let n=1;n<=N;n++){
   A=step(A,actual[n-1]);const last=Math.min(base,A.length-1);
   // The verifier gets only this packet. Parity is implicit in the source.
   const packet=[A[0]&7];
   const checks=[];
   for(let j=1;j<=last;j++)if(n!==j+1)checks.push([j,7,A[j]&7]);
   for(const k of banks[n-1]){
     const j=bitMode?1+((k-1)>>1):k, b=bitMode?((k&1)?2:4):7;
     if(n===j+1)throw Error("measured wall");
     checks.push([j,b,A[j]&b]);
   }
   const next=new Map();
   for(const d of live)for(let u=packet[0]||8;u<=36;u+=8){
      const f=step(d,u);
      if(!checks.every(([j,b,c])=>(f[j]&b)===c))continue;
      next.set(String.fromCharCode(...f),f);
      if(n>65)reset=Math.max(reset,f[64]);
   }
   live=[...next.values()];peak=Math.max(peak,live.length);
   if(!live.length)throw Error("empty");
 }
 if(reset!==1||peak!==8556)throw Error("reset mismatch");
 return {reset,peak};
}

const bank=cutColors(64,0,"optimal",true);
const earlyBits=bank.banks.slice(0,65).flat().length;
if(bank.total!==17033 || earlyBits!==211 || bank.counts[64]!==0 || earlyTen(bank.banks)!==12)throw Error("unexpected bank");
console.log({bits:bank.total,earlyBits,...sparseOnly(0,bank.banks,true)});
```
