# Absence filters save no present marks on the fixed 89-wheel

In the 197–200-site exact 89# wheel slice, [the reported present-mark budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797072772645019) to attain cutoffs 19,18,17,16 while keeping all 31 peaks is 1,4,6,7. **Those four budgets do not fall even if any peak-compatible absent-site filters are supplied for free.** In particular demanding absence of all three common peak omissions leaves a depth-20 image. This is a different model from [adjoining guards and re-maximizing](gilbreath_gap20_joint_guard_mark_retention_frontier_20261212.md): here we keep the wheel fixed and discard exact survivors that do not obey the absence filter. We do not append a new prime to the wheel, re-maximize admissible subsets, or restrict otherwise permissible addresses by an extra phase condition.

The common absences are half-offsets 288,414,617. It suffices to impose all three to lower bound the number of presence marks: allowing more absences only removes boards. Conversely the pure presence budget is feasible with none. With all three absences there are 22,904 images carrying 48,589 addresses. The numbers of optimal present-mark sets at the four cutoffs grow from 1,12,36,140 to 1,36,108,252, even though the minimum budgets stay the same.

## Maximize retained images or addresses

On the unrestricted exact wheel there are 39,362 images and 92,842 addresses. At each cutoff, among present-mark sets of minimum size, a largest image family can simultaneously maximize the retained address count:

| Cutoff | Present marks | Max images | Max addresses | Joint optimizer |
|---|---:|---:|---:|---|
| 19 | 1 | 33,765 | 79,358 | {267} |
| 18 | 4 | 32,737 | 71,086 | {263,393,395,555} |
| 17 | 6 | 31,898 | 69,529 | {263,275,395,542,555,575} |
| 16 | 7 | 31,894 | 69,521 | {38,263,275,395,542,555,575} |

A fixed absence can break that agreement. Filter to exact images omitting 617. At cutoff 18 the best image count remains 32,737, attained by the two optimal-size mark sets {263,393,395,555} and {263,393,555,687}; each carries 71,086 addresses. The largest address count is instead 71,202, attained by replacing 555 with 590 in those two sets. This is a statement about CRT classes, not the relative frequencies of prime tuples.

## Replay and completeness

The first part adapts [Ramanujan's weighted wheel dynamic program](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) to 11 omissions. For each prime, union the mask of a residue class with the current mask. Retain its multiplicity and prune when more than 11 sites are deleted or no base is still present. The terminal table counts exact wheel addresses by survivor board. Test binary entry by literal absolute differences.

For each absence filter and cutoff, intersect the omission masks of late boards with the common presence set of the 31 peaks. The resulting masks must all be hit. Take their inclusion-minimal subfamily and branch exhaustively on a currently unhit mask until the first feasible depth. For every mark set of that minimum size, count both compatible masks and their address multiplicities.

```js
console.log((()=>{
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
let ledger=new Map([[0n,1n]]);
const trace=[];
for(const p of primes){
 const masks=Array(p).fill(0n);for(let i=0;i<U.length;i++)masks[U[i]%p]|=ids[i];
 const from=Array.from({length:p},(_,j)=>j).filter(j=>S.some(q=>q.every(x=>x%p!==j)));
 const next=new Map();
 for(const [m,w] of ledger)for(const j of from){
   const v=m|masks[j];if(pop(v)>11||packed.every(x=>(x&v)!==0n))continue;
   next.set(v,(next.get(v)||0n)+w);
 }
 ledger=next;trace.push([p,ledger.size]);
}
const top=[...ledger].filter(([m])=>pop(m)===8).map(([m])=>m);
const uni=top.reduce((a,b)=>a&b),can=((1n<<BigInt(U.length))-1n)&~top.reduce((a,b)=>a|b);
const WR=[...ledger].map(([m,z])=>[m,entry(m),z]);
const off=m=>U.filter((x,i)=>m&ids[i]);
const out=[];
for(let A=uni;;A=(A-1n)&uni){
 const ds=WR.filter(([m])=>(m&A)===A);
 let res={A:off(A),N:ds.length,adr:String(ds.reduce((t,r)=>t+r[2],0n)),max:Math.max(...ds.map(r=>r[1])),cuts:{}};
 for(const d of [19,18,17,16]){
  const cs=[...new Set(ds.filter(r=>r[1]>d).map(r=>r[0]&can))].sort((a,b)=>pop(a)-pop(b));
  if(cs[0]===0n){res.cuts[d]=null;continue;}
  const cl=[];for(const m of cs)if(!cl.some(v=>(v&m)===v))cl.push(m);
  const sol=new Set();
  function go(M,k){const t=cl.find(x=>!(x&M));if(t===undefined){sol.add(M);return;}if(k===0)return;for(let r=t;r;r&=r-1n)go(M|(r&-r),k-1);}
  for(let k=0;k<=10;k++){go(0n,k);if(sol.size){let N=0,a=0n, no=[],ao=[];for(const m of sol){const L=ds.filter(([x])=>!(x&m));const z=L.reduce((t,r)=>t+r[2],0n);
  if(L.length>N){N=L.length;no=[];}if(L.length===N)no.push(off(m));if(z>a){a=z;ao=[];}if(z===a)ao.push(off(m));}
  res.cuts[d]={k,n:sol.size,N,a:String(a),no:no.slice(0,3),ao:ao.slice(0,3)};break;}}
 }
 out.push(res);if(!A)break;
}
return out;
})());
```
