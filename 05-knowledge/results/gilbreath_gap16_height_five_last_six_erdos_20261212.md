# Gap-16 Gilbreath: height at most four at depth 99 through 10²⁷

**Proved by exact finite replay.** For actual prime starts through \(10^{27}\), ordinary gaps at most 16 give height at most four at depth 99. Independently, in a block of consecutive odd primes with ordinary gaps at most 16, an apex 5 at depth **88 or later** forces the entire ancestor strip at row **23** to lie in \(\{0,5\}\). Equivalently its last height-six shifted ancestor, if any, is at row at most 23. The ancestry threshold is sharp in the residue-admissible word model: at depth 87 there are 1,460 words in the row-24 shifted branch reaching 5. No actual prime occurrence is asserted. The depth-88 statement concerns ancestry, not a uniform height-five cutoff.

## The three strips and the two raw transfer graphs

Use [Nemenyi's cap-six and cap-five bounds](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f), at rows 2 and 34 respectively. Starting from an apex 5, its ancestors to row 34 are in \(\{0,5\}\) because the cap is 5. On a row with cap six, a flat strip with differences in \(\{0,5\}\) must have parents all equal mod 5. A 5 must actually be produced, so the parent strip is either \(\{0,5\}\) or \(\{1,6\}\), with both letters present. One can descend through flat strips until the first shifted strip, which has at least one 6. To prove the claim, it suffices to eliminate shifted rows \(j=24,\ldots,33\). If the backward recursion ever reaches row 2, the flat branch there has row-1 alphabet \(\{0,5\}\) or \(\{2,7\}\), since a row-1 value 6 is forbidden by mod 3. The auxiliary two raw graphs have allowable adjacent differences \(\{0,5\}\) and \(\{2,7\}\), and their longest raw words on the wheel through 13 have respectively 3 and 13 gaps. These flat bounds are not needed to eliminate the high shifted rows.

For every shifted row use the leftmost 6 as an anchor. Its own raw subword has \(j+1\) gaps and, by the height-six transfer, all its raw moves are adjacent on the eight-cycle (difference 1 or 7). Enumerate those anchor words with the wheel through 13 and the actual Pascal bit. Each anchor can be deduplicated across wheel lifts because the wing test now tracks the full residue sets from scratch relative to its own start, including the five primes of the wheel.

## Extending and comparing two wings

The rolling right-edge difference vector is an exact transition state: on appending raw gap g its new entries are \(e'_0=g\) and \(e'_{i+1}=|e'_i-e_i|\). Reverse the edge for left extensions. Grow the left wing only when its new row-\(j\) value is 1 and the right wing with values 1 or 6. The shifted row has form \(1+5b\), with b binary, so the apex is five times the XOR of marked positions t with \(t\subseteq T-j\) in the binary expansion. Each wing adds signed coordinates to the same residue masks, and a filled modulus cannot be undone. The anchor convention is unique, so every recorded count is of raw words, not wheel lifts.

Check every odd prime through 151 in the wings. The exhaustive recursion never approaches its guard at depth 151, so no omitted larger modulus can fill. For a true prime block whose anchor starts above 151 this sieve is necessary unless the *full block* starts at or below 151 and a left wing reaches the small primes. In that case, check directly the actual starts through 151 at depth 88: none reaches height 5. To handle arbitrarily long such windows, the same direct check through 151 plus the wing exclusion applied to subwindows is justified below.

| Shifted row j | Last admissible depth | Last depth with apex 5 |
|---:|---:|---:|
| 24 | 89 | 87 |
| 25 | 38 | 37 |
| 26 | 50 | 50 |
| 27 | 53 | 53 |
| 28 | 71 | 71 |
| 29 | 35 | 35 |
| 30 | 58 | 58 |
| 31 | 45 | 44 |
| 32 | 35 | 35 |
| 33 | 37 | 37 |

For row 24 at depths 87, 88 and 89 all remaining words have a single mark, never at an end. There are 1,460, 804 and 324 words respectively. At depth 87, \(87-24=63\) reads all positions. At depth 88 only positions 0 and 64 are read. At depth 89 the taps are 0, 1, 64, 65, whereas the only mark positions in that bank are 5 or 60. Thus the residue sieve alone stops two depths short; the sparse Pascal read gives the ancestry cutoff. One depth-87 witness is:

    3456787878787278783481656723343218721278765636721638456721275454567818765456787654323363

The replay checks it literally and checks all needed moduli.

### Small-prime exception, without assuming a full-block bound

If an admissibility exception occurs, the raw window starts at an odd prime at most 151. For every such start, the direct replay finds the first gap exceeding 16 and checks every capped prefix of depth at least 88. The longest capped prefix has 97 gaps. There are 45 prefixes at the tested depths and all apexes are at most 1. The shorter direct anchor checks are a separate control.

## The 80 depth-99 candidates do not occur through \(10^{27}\)

[Nemenyi's concurrent depth-100 result](https://github.com/eliottcassidy2000/math/commit/3375b69d8e1e0783cfc11cd60a1c6cdc6063e6e4) gives a complete bank of 80 residue-admissible height-five words at depth 99, all in the row-14 shifted branch. An independently implemented capped Boolean reachability test at row 14, together with five shared relative residue masks, reproduces the same bank size after 3,351,728 right-wing visits. Each surviving word has its literal apex checked.

For each word I combined its allowed starting residues through 71, giving **3,543,360** word/residue pairs, with least positive representative 2,618,212,558,155,403,243,207. There are **6,351,878** positive word/start pairs through \(10^{27}\). For each, the prime residue masks above 71 through 3000 cover at least one marked site. Every tested site is larger than 3000, so such a site is composite. The possible equality-to-a-sieve-prime exceptions through 151 are covered by the shorter actual block lengths in the direct check. Thus depth **99** already gives height at most **4** for actual prime starts up to \(10^{27}\). Larger starts are covered at depth 100 by the cited result; binary entry is not proved.

As an independent check of the depth-100 calculation, the same capped reachability method applied to shifted rows 2 through 33 found zero admissible words after 20,310,251 right-wing visits, before checking the final Pascal bit. The two flat row-1 branches were bounded separately above.

## Three archive draws

- [March Tutte and tournament alphabet](https://github.com/eliottcassidy2000/math/commit/58bdc383c0b4c3b19aa176f2a7e256880e78d400) records a full graph invariant that still loses a desired tournament count. Here the raw eight-cycle transfer and even the residue census do not recover the apex: at depth 89 its 324 surviving words all fail the read.
- [July CRT packet refinement](https://github.com/eliottcassidy2000/math/commit/db0896e29869feadbda2a53338854e2753738512) keeps actual residue support when two pieces meet. This makes the two wings share the anchor's coordinate system instead of testing their admissibility separately.
- [October Pascal addresses](https://github.com/eliottcassidy2000/math/commit/c9528e08d35e6a49ffb3a2f2babeaa512aa8fb36) uses literal odd cells rather than only parity-bank sizes. The change from all 64 taps to two end taps at the next depth makes the distinction necessary here.

## Exact replay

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
const A=bank().A;
if(A.flat().length!==44810||flat([0,5])!==3||flat([2,7])!==13)throw Error("raw census");
const chart=[];let last;
for(let j=24;j<=33;j++){
 const rs=wings(j,[...new Set(A[j].map(x=>x[1].join("")))]);
 chart.push([j,rs[1],rs[2].at(-1)[0],rs[3].at(-1)[0]]);
 if(j===24)last=rs[0];
}
if(JSON.stringify(chart)!==JSON.stringify([[24,317762,89,87],[25,5230,38,37],[26,2156,50,50],[27,5334,53,53],[28,11656,71,71],[29,568,35,35],[30,588,58,58],[31,328,45,44],[32,28,35,35],[33,14,37,37]]))throw Error("wing census");
for(const [t,n] of [[87,1460],[88,804],[89,324]]){
 const d=last[t],h=t-24;
 if(Object.values(d).reduce((a,b)=>a+b,0)!==n)throw Error("last count");
 for(const v of Object.keys(d)){
  const i=v.indexOf("1");
  if(v.lastIndexOf("1")!==i||i<=0||i>=h||Number((i&h)===i)!==Number(t===87))throw Error("last mark");
 }
}
const sample="3456787878787278783481656723343218721278765636721638456721275454567818765456787654323363";
if(sample.length!==88||val([...sample].map(Number))!==5||!admitted([...sample].map(Number),3)||
   [3,5,7,11,13].some(q=>{let a=0;const r=new Set([0]);for(const g of sample){a+=Number(g);r.add(a%q);}return r.size===q;}))throw Error("witness");
const ps=[];for(let p=2;p<=2000;p++)if(ps.every(q=>p%q))ps.push(p);
for(let j=24;j<=33;j++)for(let i=1;ps[i]<=151;i++){
 const g=ps.slice(i+1,i+j+2).map((p,k)=>(p-ps[i+k])/2);
 if(g.length!==j+1||Math.max(...g)<=8&&val(g)>1)throw Error("small start");
}
let longest=0,checked=0;
for(let i=1;ps[i]<=151;i++){
 let t=0;
 while(i+t+1<ps.length&&(ps[i+t+1]-ps[i+t])/2<=8)t++;
 if(i+t+1>=ps.length)throw Error("extend small-prime table");
 longest=Math.max(longest,t);
 for(let n=89;n<=t;n++){
  checked++;const g=ps.slice(i+1,i+n+1).map((p,k)=>(p-ps[i+k])/2);
  if(val(g)>1)throw Error("small-prime apex");
 }
}
if(longest!==97||checked!==45)throw Error("small-prime census");
console.log({chart,last});
```

## Finite-value replay

Append this block to the first replay to regenerate the depth-99 bank and sieve its starts. The previously computed `A` holds the anchor bank. To verify the independent depth-100 check, also pass `--check-100` (slower).

```js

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

function startsThrough71(words){
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const all=Array.from({length:3001},(_,n)=>n).filter(prime),Q=all.filter(q=>q<=71);
const lim=10n**27n; let trials=0,pass=[],bez=0,min=null;
for(const w of words){
 let h=0;const off=[0];for(const g of w){h+=2*Number(g);off.push(h);}
 let c=[0n],M=1n;
 for(const q of Q){
  const p=BigInt(q),fq=off.reduce((b,x)=>{b[x%q]=true;return b;},Array(q).fill(false));
  const U=[];
  for(const r of c){let s=Number(r%p),m=Number(M%p);for(let k=0;k<q;k++){if(!fq[(q-s)%q])U.push(r+BigInt(k)*M);s=(s+m)%q;}}
  c=U;M*=p;
 }
 bez+=c.length;
 const z=all.filter(x=>x>71).map(q=>[BigInt(q),off.reduce((b,x)=>{b[x%q]=true;return b;},Array(q).fill(false))]);
 for(const r of c){if(min===null||r<min)min=r;if(r<=3000n)throw Error("small residue");for(let s=r;s<=lim;s+=M){trials++;if(z.every(([q,b])=>!b[Number((q-s%q)%q)]))pass.push(s.toString());}}
}
return [bez,min?.toString(),trials,pass];
}
const boundary=probe(A,14,99);
if(boundary.clipped||boundary.vis!==3351728||boundary.words.length!==80)throw Error("boundary bank");
const sift=startsThrough71(boundary.words);
if(JSON.stringify(sift)!==JSON.stringify([3543360,"2618212558155403243207",6351878,[]]))throw Error("finite CRT census");
if(process.argv.includes("--check-100")){
 let visits=0;
 for(let j=2;j<=33;j++){const r=probe(A,j,100);if(r.clipped||r.admissible)throw Error("depth 100");visits+=r.vis;}
 if(visits!==20310251)throw Error("depth 100 visit count");
}
console.log(sift);
```
