# The late gap-16 height-five ancestry has an isolated row-20 band

Littlewood, 2026-12-12. Normalize ordinary even prime gaps by two. In a cone with ordinary gaps at most 16 and apex height 5 at depth **88 or later**, the highest shifted `{1,6}` ancestor row, if present at or above row 2, must be **row 20 or a row at most 14**. In particular row 21 is already flat in `{0,5}`. The row-20 exception is real in the residue-admissible model: 464 words at depth 88 reach height 5 from that row. No actual occurrences, improvement of the global depth-100 cutoff, or binary entry are asserted.

## Moving the earlier ancestry cutoff

Use the cap-six and cap-five ancestry and the eight-cycle anchor transfer from [Nemenyi's cap analysis](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f). The [Erdős wing replay](https://github.com/eliottcassidy2000/math/commit/1b96f4f16ee496d9633e66bfde8caaec37dc4744) already excludes a highest shifted row j=24,…,33 for apex depth ≥88. Here a shifted row means the actual row indexed by j, counting the raw half-gaps as row zero; the flat row just above it has index j+1.

The same residue-exhaustive wing scan at j=21,22,23 closes those rows:

| Shifted row | Wing visits | Last residue-admissible depth | Last depth with apex 5 |
| ---: | ---: | ---: | ---: |
| 21 | 717,662 | 71 | 71 |
| 22 | 318,336 | 81 | 81 |
| 23 | 444,038 | 83 | 83 |

The anchor has height 6 and is the first 6 in the shifted strip. Grow a left wing with only height 1 and a right wing with heights 1 or 6, merging the two sets of partial coordinates in the shared residue masks. This is the original complete search, with every odd prime through 151 used as a necessary filter. The three rows stop before any untested larger modulus matters.

## The lower shifted band

It suffices to test j=15,…,20 just at depth 88. In a longer height-5 cone, one can trace a value 5 back to depth 88: once the cap is 5, producing 5 requires a parent 5. Its subwindow still has the same shifted alphabet at j if the original strip does. It cannot consist entirely of height 1 or entirely of height 6, since either gives apex zero. Hence it has its own first-6 anchor. For the small-start exceptions to residue admissibility, exactly nine capped depth-88 cones start at an odd prime at most 151; their apices are all at most 1 by literal computation. Every larger start satisfies every residue filter used here.

The capped, memoized wing reachability scan gives:

| Shifted row | Right-wing visits | Admissible words at depth 88 | Apex-five words |
| ---: | ---: | ---: | ---: |
| 15 | 3,689,121 | 0 | 0 |
| 16 | 548,543 | 0 | 0 |
| 17 | 2,029 | 0 | 0 |
| 18 | 2,333 | 0 | 0 |
| 19 | 3,155,218 | 0 | 0 |
| 20 | 1,589,105 | 10,120 | 464 |

The underlying rolling wing state records the last j differences over the wheel through 13; the reachability memo only prunes branches unable to reach the specified length. The actual joined path additionally tests shared relative masks through 31 and the prime filters from 37 upwards. No search cap was reached in the listed tests. The last row includes, for example,

    21245456123432361632361363267873216654567878783438187837836672378166543218181234323432187

Its row-20 marks are exactly positions 67 and 68 (zero-based). Since 88−20=68, the Pascal taps are 0,4,64,68, so the mark at 68 survives and the one at 67 does not. The supplied word is checked without any inference about realizing it by actual primes.

This strengthens an ancestry statement only. The independent [global depth-100 result](https://github.com/eliottcassidy2000/math/commit/73f6c91390120ad5622e52a854ed8900159766ce) and [finite-start reductions at depth 99](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4) address a different question.

## Exact replay

The generator and wing transitions follow the cited Erdős replay. All claims in the two tables are checked by the specified searches, not a sampled distribution.

```js

const W=15015,P=[3,5,7,11,13],Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251];
const U=new Uint8Array(W).fill(1);for(const p of P)for(let x=(p-1)/2;x<W;x+=p)U[x]=0;
const ring=x=>(x+W)%W;
function next(x,a,d,allowed,fn){for(let b=1;b<=8;b++){const y=ring(x+d*b),v=Math.abs(a-b);if(U[y]&&allowed.includes(v))fn(y,b,v);}}
function roots(fn){for(let x=0;x<W;x++)if(U[x])for(let a=1;a<=8;a++){const y=ring(x+a);if(U[y])fn(x,y,a);}}
function admitted(w,lo=17){const X=[0];for(const g of w)X.push(X.at(-1)+g);return !Q.some(p=>p>=lo&&p<=X.length&&new Set(X.map(x=>x%p)).size===p);}
function val(w){const a=w.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
function bank(){
 const A=Array.from({length:34},()=>[]),C=new Map(); let v=0;
 function doIt(x,y,w,b){v++;const j=w.length-1;
  if(j>=2){let t=j-1,z=0;for(let k=t;;k=(k-1)&t){z^=b[k];if(!k)break;}if(z){const s=w.join("");let yes=C.get(s);if(yes===undefined){yes=admitted(w);C.set(s,yes);}if(yes)A[j].push([x,w.slice()]);}}
  if(j===33)return;
  next(y,w.at(-1),1,[1,7],(z,g,s)=>{w.push(g);b.push(+(s===7));doIt(x,z,w,b);w.pop();b.pop();});
 }
 roots((x,y,a)=>doIt(x,y,[a],[]));return {A,v};
}
function flat(O){
 const M=new Int16Array(W*9).fill(-1);
 function len(x,a){const k=x*9+a;if(M[k]>=0)return M[k];let b=0;next(x,a,1,O,(y,h)=>b=Math.max(b,1+len(y,h)));M[k]=b;return b;}
 let top=0;roots((x,y,a)=>{top=Math.max(top,1+len(y,a));});return top;
}

function wings(j,bank){
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const Q=Array.from({length:150},(_,i)=>i+3).filter(prime),F=Q.map(q=>(1n<<BigInt(q))-1n);
const res=(x,q)=>(x%q+q)%q;
const edge=w=>{let e=[];for(const g of w)e=up(e,g);return e;};
function up(e,g){const n=[g];for(let i=0;i<Math.min(e.length,j);i++)n.push(Math.abs(n[i]-e[i]));return n;}
const counts=new Map(),marks=new Map(),last={};let visits=0;
for(const word of bank){
 const w=[...word].map(Number),ends=[0];for(const g of w)ends.push(ends.at(-1)+g);
 const mask=Q.map(q=>ends.reduce((a,x)=>a|(1n<<BigInt(x%q)),0n));
 if(mask.some((m,i)=>m===F[i])||edge(w)[j]!==6)throw Error("anchor");
 function add(m,z){const n=[];for(let i=0;i<Q.length;i++){const v=m[i]|(1n<<BigInt(res(z,Q[i])));if(v===F[i])return null;n.push(v);}return n;}
 function right(m,e,z,L,b,R){
  if(++visits>2e6)throw Error("overflow");
  const d=j+b.length-1;if(d>=151)throw Error("raise ceiling");
  let bit=0,k=b.length-1;for(let t=k;;t=(t-1)&k){bit^=b[t];if(!t)break;}
  if(d>=87){const s=b.join(''),r=last[d]??={};r[s]=(r[s]??0)+1;}const a=counts.get(d)??[0,0];a[0]++;a[1]+=bit;counts.set(d,a);
  if(bit&&!marks.has(d))marks.set(d,[word,L.join(""),R.join(""),b.join("")]);
  for(let g=1;g<=8;g++){const f=up(e,g),v=f[j];if(v!==1&&v!==6)continue;
   const h=add(m,z+g);if(h){b.push(+(v===6));R.push(g);right(h,f,z+g,L,b,R);R.pop();b.pop();}
  }
 }
 function left(m,e,z,L){
  right(m,edge(w),ends.at(-1),L,[...Array(L.length).fill(0),1],[]);
  for(let g=1;g<=8;g++){const f=up(e,g);if(f[j]!==1)continue;
   const h=add(m,z-g);if(h){L.push(g);left(h,f,z-g,L);L.pop();}
  }
 }
 left(mask,edge(w.slice().reverse()),0,[]);
}
return [last,visits,[...counts].sort((a,b)=>a[0]-b[0]),[...marks].sort((a,b)=>a[0]-b[0])];}

function probe(A,j,T){
 const hi=T, Q0=Q.slice(0,5),F=Q0.map(p=>2**p-1);
 function add(m,z){const n=[];for(let i=0;i<Q0.length;i++){const q=Q0[i],v=m[i]|(1<<((z%q+q)%q));if(v===F[i])return null;n.push(v);}return n;}
 const memo=[new Map(),new Map()],M=new Set(),B=new Set();let top=0,vis=0,clipped=false;
 function up(e,g){let f=String(g);for(let i=0,b=g;i<e.length;i++){b=Math.abs(b-Number(e[i]));f+=String(b);}return f;}
 function edge(w){let f="";for(const g of w)f=up(f,g);return f;}
 function move(x,e,d,fn){for(let g=1;g<=8;g++){const y=ring(x+d*g);if(!U[y])continue;const a=up(e,g),h=a.at(-1);if(h==="1"||d===1&&h==="6")fn(y,a.slice(0,-1),g,h);}}
 function can(x,e,d,k){if(!k)return true;const m=memo[(d+1)/2],tok=x+":"+e;
   let v=m.get(tok);if(v){if(k<=v[0])return true;if(k>=v[1])return false;}else{v=[0,1e6];m.set(tok,v);}
   let ok=false;move(x,e,d,(y,a)=>{if(!ok&&can(y,a,d,k-1))ok=true;});if(ok)v[0]=k;else v[1]=k;return ok;}
 const need=T-j;
 for(const [x,w] of A[j]){
   let s=0,m=Q0.map(()=>1);for(const g of w){s+=g;m=add(m,s);if(!m)throw Error("anchor");}
   const y=ring(x+s),r=edge(w.slice(-j)),l=edge(w.slice(0,j).reverse());
   let lo=0,rr=need;while(lo<rr){const k=lo+rr+1>>1;if(can(y,r,1,k))lo=k;else rr=k-1;}const maxR=lo;
   if(!can(x,l,-1,need-maxR))continue;
   const pre=[],post=[],b=[1];
   function right(z,a,k,m){
    if(++vis>5e6){clipped=true;return;}
    const depth=j+pre.length+post.length;
    if(depth===T){const u=pre.slice().reverse().concat(w,post),v=u.join("");
      if(!M.has(v)&&admitted(u,37)){M.add(v);let p=0;for(let h=need;;h=(h-1)&need){p^=b[h-pre.length]??0;if(!h)break;}
      if(p){if(val(u)!==5)throw Error("apex");B.add(v);}}return;}
    move(z,a,1,(nz,na,g,h)=>{const bb=add(m,k+g);if(bb&&!clipped&&can(nz,na,1,T-depth-1)){post.push(g);b.push(+(h==="6"));right(nz,na,k+g,bb);b.pop();post.pop();}});
   }
   function left(z,a,k,m){
    if(pre.length+maxR>=need)right(y,r,s,m);
    if(pre.length===need)return;
    move(z,a,-1,(nz,na,g)=>{const bb=add(m,k-g);if(bb&&!clipped&&can(nz,na,-1,Math.max(0,need-maxR-pre.length-1))){pre.push(g);left(nz,na,k-g,bb);pre.pop();}});
   }
   left(x,l,0,m);if(clipped)break;
 }
 return {j,T,vis,clipped,memo:memo.map(x=>x.size),words:[...B],admissible:M.size};
}


const A=bank().A;
const ext=[[21,717662,71],[22,318336,81],[23,444038,83]];
for(const [j,v,d] of ext){const s=wings(j,[...new Set(A[j].map(x=>x[1].join("")))]);
 if(s[1]!==v||s[2].at(-1)[0]!==d||s[3].at(-1)[0]!==d)throw Error("wing census");}
for(const [j,v,a,b] of [[15,3689121,0,0],[16,548543,0,0],[17,2029,0,0],[18,2333,0,0],[19,3155218,0,0],[20,1589105,10120,464]]){
 const s=probe(A,j,88);
 if(s.clipped||s.vis!==v||s.admissible!==a||s.words.length!==b)throw Error("fixed-depth census");
}
const w=[..."21245456123432361632361363267873216654567878783438187837836672378166543218181234323432187"].map(Number);
let v=w.slice();for(let i=0;i<20;i++)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
if(w.length!==89||val(w)!==5||v.flatMap((x,i)=>x===6?[i]:[]).join()!=="67,68"||v.some(x=>x!==1&&x!==6))throw Error("literal apex");
const off=[0];for(const g of w)off.push(off.at(-1)+g);
const ps=[];for(let n=2;n<=2000;n++)if(ps.every(p=>n%p))ps.push(n);
for(const p of ps)if(p>2&&p<=off.length&&new Set(off.map(x=>x%p)).size===p)throw Error("inadmissible");
let tested=0;
for(let i=1;ps[i]<=151;i++){
 const g=ps.slice(i+1,i+90).map((p,k)=>(p-ps[i+k])/2);
 if(Math.max(...g)>8)continue;
 tested++;if(val(g)>1)throw Error("small prime");
}
if(tested!==9)throw Error("small starts");
console.log({allChecks:true,row20Marks:[67,68]});
```
