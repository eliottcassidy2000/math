# Four adaptive CRT queries detect late binary entry in the gap-20 wheel

For the [16,581 start addresses of the gap-20 wheel selecting at least 198 sites](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d), ask for one exact start residue at a chosen prime at a time. To decide whether the first binary row is **after depth 16**, the unique minimum fixed bank has **eight** primes, but adaptive queries need only **four** in the worst case. An optimal first query is 71 or 83; no other first query attains four. These are decisions on the full wheel survivor sets, not on arbitrary admissible completions or on actual prime starts.

| Promise on number of sites | Target | Minimum fixed primes | Worst-case adaptive queries |
|--|--|--:|--:|
| 198–200 | First binary depth | 9 | 8 |
| 198–200 | Is depth above 16? | 8 | 4 |
| Exactly 198 | First binary depth | 9 | 8 |
| Exactly 198 | Is depth above 16? | 8 | 4 |
| Exactly 199 | First binary depth | 6 | 6 |
| Exactly 200 | First binary depth | 2 | 2 |

In order, the variable coordinate primes are (47,59,61,67,71,73,79,83,89). The fixed bank for the late/not-late question is precisely all but 67, with or without the exact-198 promise. For exact depth at 199 the unique minimum bank is (47,61,71,73,79,83), and at 200 it is (71,83).

## A physical four-arm lower bound

Write addresses as the forbidden **half-offset** classes, converting any reported residue r at q to start class −2r mod q. The address
`(38,1,18,16,8,40,34,7,53)`
first turns binary at depth 17. Changing just one of these coordinates gives the following other legal addresses (each still selects 198 sites, as can be checked in the original wheel):

| Prime | Change the forbidden class to | New first binary depth |
|--:|--:|--:|
| 47 | 6 | 13 |
| 61 | 39 | 13 |
| 71 | 60 | 14 |
| 83 | 18 | 15 |

Any exact adaptive path on the center address must query all four of these coordinates, since for each one an opposite answer differs nowhere else. The replay certifies that four suffice by a finite decision tree calculation, so this lower bound is tight. The effect of adaptivity is branch selection, not a universally valid four-prime projection. For example, an optimal tree first reads q=71. At class 8 it probes 47 and then chooses whether to read 73 or 61; at class 30 it instead probes 83 next.

## Exact certificate

Enumerate the address lists using the six-base, 208-site envelope, retaining all residue choices through 89 whose partial omission masks can still select at least 198 sites and contain a base shape. Do not merge addresses that select the same survivor set; they are separate possible observations. Their stopping depths may be computed once per resulting omission mask by literal unsigned differences.

A prime is indispensable in any fixed bank if dropping it from the full observation leaves a pair with different target values. For each row of the table the set of these indispensable primes already suffices, proving uniqueness of the fixed minimum. For adaptation, each state of the search is a fiber A of the queried coordinates. A pure fiber costs zero; a mixed fiber costs
`1 + min_q max_r cost(A ∩ {address at q = r})`,
using unqueried primes q with at least two nonempty responses. This recurrence is exact by conditioning on the first query. The replay tracks the used coordinate set and the first address index in a fiber (these determine the entire fiber); it also checks the possible optimal root queries.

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
function optimal(tag,subset){
 const I=T.flatMap(([r,m],i)=>subset(keep.get(m))?[i]:[]);
 const keys=T.map(([r,m])=>tag(keep.get(m),m));
 const memo=new Map(),width=1<<qs.length,full=width-1;
 function solve(a,m){
  const id=a[0]*width+m;
  if(memo.has(id))return memo.get(id);
  const q=keys[a[0]];
  if(a.every(i=>keys[i]===q)){memo.set(id,0);return 0;}
  let best=qs.length-((full^m).toString(2).match(/1/g)||[]).length;
  for(let j=0;j<qs.length;j++)if(m>>j&1){
    const D=new Map();
    for(const i of a){const k=T[i][0][qs[j]];if(!D.has(k))D.set(k,[]);D.get(k).push(i);}
    if(D.size<=1)continue;
    const B=[...D.values()].sort((x,y)=>y.length-x.length);
    let d=0;for(const b of B){d=Math.max(d,1+solve(b,m^(1<<j)));if(d>=best)break;}
    best=Math.min(best,d);if(best===1)break;
  }
  memo.set(id,best);return best;
 }
 const n=solve(I,full), roots=[];
 for(let j=0;j<qs.length;j++){
  const B=new Map();
  for(const i of I){const k=T[i][0][qs[j]];if(!B.has(k))B.set(k,[]);B.get(k).push(i);}
  if(B.size>1&&1+Math.max(...[...B.values()].map(a=>solve(a,full^(1<<j))))===n)roots.push(primes[qs[j]]);
 }
 return {n,roots,states:memo.size};
}

function fixed(tag,sub){
 const Z=T.filter(([_,m])=>sub(keep.get(m)));
 function reads(B){
  const D=new Map();
  for(const [x,m] of Z){
   const k=String.fromCharCode(...B.map(i=>x[i])),v=tag(keep.get(m),m);
   if(D.has(k)&&D.get(k)!==v)return false;D.set(k,v);
  }
  return true;
 }
 const indispensable=qs.filter(i=>!reads(qs.filter(j=>i!==j)));
 if(!reads(indispensable))throw Error("not a unique minimum bank");
 return indispensable.map(i=>primes[i]);
}
const yes=()=>true,is198=v=>v.n===198,is199=v=>v.n===199,is200=v=>v.n===200,depth=v=>v.d,slow=v=>v.d>16;
const T0=[];
for(const [tag,sub] of [[depth,yes],[slow,yes],[depth,is198],[slow,is198],[depth,is199],[depth,is200]]){
 const f=fixed(tag,sub),o=optimal(tag,sub);T0.push([f,o.n,o.roots]);
}
const all=[47,59,61,67,71,73,79,83,89], no67=all.filter(x=>x!==67);
const exp=[[all,8,[59,61,67,71,73,79,83,89]],[no67,4,[71,83]],[all,8,all],[no67,4,[71,83]],[[47,61,71,73,79,83],6,[47,61,71,73,79,83]],[[71,83],2,[71,83]]];
if(T.length!==16581||keep.size!==6498||JSON.stringify(T0)!==JSON.stringify(exp))throw Error("queries");
function at(v){const a=T.find(([w])=>qs.every((j,k)=>w[j]===v[k]));if(!a)throw Error("address");return keep.get(a[1]).d;}
const z=[38,1,18,16,8,40,34,7,53];
if(at(z)!==17)throw Error("star center");
for(const [p,v,d] of [[47,6,13],[61,39,13],[71,60,14],[83,18,15]]){
 const w=z.slice();w[all.indexOf(p)]=v;if(at(w)!==d)throw Error("star arm");
}
console.log(T0);

```
