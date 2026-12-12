# One erased read costs nineteen hybrid probes in the near-optimal gap-20 wheel

In the [16,581-address 198–200-site wheel family](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d), decide whether the first binary depth exceeds 16. A fixed probe is either the full start residue at one wheel prime or one physical site-membership bit. Count distinct probes only.

| Allowed fixed probes | Minimum without loss | Minimum tolerating one known erasure |
|--|--:|--:|
| Prime residues only | 8 | impossible |
| Site membership only | 11 | impossible |
| Mixed prime and site | 8 | **19** |

There are exactly 1,080 optimal mixed banks at each of the attainable sizes 8 and 19, and 36 optimal site-only banks at size 11. The eight-read mixed minimum does not improve the earlier [residue-only minimum](https://github.com/eliottcassidy2000/math/commit/1643f2766afe7f63e1c1530231c46d6b4625973a), but the physical reads make the missing-residue guarantee possible. This is a decision about *observations* of the fixed wheel, not a present-mark repair that filters the allowed boards.

A nineteen-read bank is:
- residues at 71, 79, 83, 89;
- site bits at half-offsets 18, 38, 39, 252, 275, 353, 393, 395, 402, 422, 539, 555, 557, 590, 687.

One arbitrary **unknown error**, rather than a known erasure, is impossible even with all distinct hybrid probes. The two forbidden half-residue addresses
```
primes: 47 59 61 67 71 73 79 83 89
fast:    6  1 18 16 69 40 34 57 58
late:    6  1 18 16 69 40 37 57 58
```
first become binary at depths 15 and 17. Their only differing site bit is 590. The two full transcripts therefore differ exactly at prime 79 and site 590; either read type alone has distance one, and a mixed record can be within one wrong answer of both. In particular every one-erasure-tolerant bank must include **both** of those probes. Conversion to start residues is r ↦ −2r at each prime.

## Pair differences and exact optimization

There are 93 late addresses and 16,488 fast ones. For every opposite-label pair, form the set of sites where membership differs and primes where residues differ. The resulting 365,168 distinct sets reduce to **48 inclusion-minimal sets**. Cardinalities 2,3,4,5,6,8 occur with frequencies 1,28,9,8,1,1. A fixed bank must meet each such set at least once, or at least twice for one known erasure. Inclusion-minimal sets suffice for either threshold; projecting them to site coordinates gives the site-only calculation.

Search budgets in increasing order. At an unmet constraint branch on every choice of its remaining deficit in the unselected part. This covers every feasible completion of the current proposed bank, and disjoint unmet parts give an additive lower bound on the number of further probes. Memoizing chosen sets avoids duplicate counting. The replay includes the literal wheel enumeration and binary-depth tests; all pairwise comparisons are integer masks.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}

const primes=ps.filter(p=>p>2&&p<=89);

const P=primes.map(q=>{
 const a=Array(q).fill(0n);for(let i=0;i<U.length;i++)a[U[i]%q]|=ids[i];
 return a.flatMap((m,j)=>S.some(s=>s.every(x=>x%q!==j))?[[j,m]]:[]);
});
const T=[],keep=new Map(),path=[];
function visit(i,m){
 if(i===P.length){T.push([path.slice(),m]);return;}
 for(const [j,a] of P[i]){
  const x=m|a;if(pop(x)>10||packed.every(s=>(s&x)!==0n))continue;
  path.push(j);visit(i+1,x);path.pop();
 }
}
visit(0,0n);
for(const [r,m] of T)if(!keep.has(m))keep.set(m,{n:208-pop(m),d:entry(m),shape:packed.map(s=>+(0n===(s&m))).join("")});
const qs=primes.flatMap((p,i)=>new Set(T.map(([x])=>x[i])).size>1?[i]:[]);

const words=T.map(([a,m])=>[a,m,keep.get(m).d>16]);
const hot=words.filter(x=>x[2]), cold=words.filter(x=>!x[2]);
const cbit=qs.map((_,i)=>1n<<BigInt(U.length+i));
const M0=new Set();
for(const [a,x] of hot)for(const [b,y] of cold){
 let z=x^y;
 for(let j=0;j<qs.length;j++)if(a[qs[j]]!==b[qs[j]])z|=cbit[j];
 if(!z)throw Error("identical");
 M0.add(z);
}
const raw=[...M0].map(m=>[pop(m),m]).sort((x,y)=>x[0]-y[0]);
const basis=[];
for(const [k,m] of raw)if(!basis.some(b=>(b&m)===b))basis.push(m);
const labels=[...U.map(x=>"s"+x),...qs.map(i=>"p"+primes[i])];
const show=m=>labels.filter((_,i)=>m>>BigInt(i)&1n);

function solve(k,only=null){
 const cs=basis.map(m=>only===null?m:m&only);
 if(cs.some(x=>pop(x)<k))return null;
 let visits=0;
 for(let lim=1;lim<30;lim++){
  let best=null,count=0,seen=new Set();
  function go(A){
   if(seen.has(A))return;
   seen.add(A);visits++;const left=lim-pop(A);if(left<0)return;
   let Q=null,t=0,mn=Infinity,un=0n,budget=0;
   for(const a of cs){
    const b=k-pop(a&A);if(b<=0)continue;
    const c=a&~A,d=pop(c),g=b===1?d:d*(d-1)/2;
    if(!(un&c)){un|=c;budget+=b;if(budget>left)return;}
    if(g<mn){Q=c;t=b;mn=g;}
   }
   if(Q===null){count++;best??=A;return;}
   if(t>left)return;
   for(let a=Q;a;a&=a-1n)if(t===1)go(A|(a&-a));
   else for(let b=a&(a-1n);b;b&=b-1n)go(A|(a&-a)|(b&-b));
  }
  go(0n);if(best!==null)return {lim,count,ex:show(best),visits};
 }
 throw Error("too large");
}
const siteMask=(1n<<BigInt(U.length))-1n;
const out=[solve(1),solve(2),solve(1,siteMask),solve(2,siteMask)];
if(hot.length!==93||cold.length!==16488||M0.size!==365168||basis.length!==48)throw Error("pair census");
if(JSON.stringify(out.map(x=>x?[x.lim,x.count]:null))!==JSON.stringify([[8,1080],[19,1080],[11,36],null]))throw Error("optimal banks");
const a=[6,1,18,16,69,40,34,57,58], b=a.map((x,i)=>primes[qs[i]]===79?37:x);
function row(v){return T.find(([s])=>qs.every((j,i)=>s[j]===v[i]));}
const [x,m]=row(a),[y,n]=row(b);
if(String(show(m^n))!=="s590"||keep.get(m).d!==15||keep.get(n).d!==17)throw Error("distance-two witness");
console.log(out);

```
