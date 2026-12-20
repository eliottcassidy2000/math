# A two-bit row-110 fault is a different arithmetic test

Continue the [one-bit census](https://github.com/eliottcassidy2000/math/blob/92087be86982497e61e0a3e49aa09967ad980fa8/research/cauchy-gilbreath-row110-one-seed-bit-wheel-obstructions.md) on all 262,144 actual consecutive-prime half-gaps after 3, with bins {1,2}, {3,4}, … . There are exactly **432** completions with **two** changes in row-110 parity that pass mod 3 and mod 5. All 432 keep the right endpoint. In contrast, no one-bit change survives those primes. The family is not a counterexample to Gilbreath or an alternative consecutive-prime tape.

## From 34 billion pairs to a short scan

For a changed output at j, let L_j be the one-sided inverse pulse supported on raw indices i≤j, and R_j its forward counterpart starting at i=j+110. Both use the coefficients binom(109+r,109) modulo two with their own origin. A pair of faults j<k is the XOR of two such pulses once one pins an intervening interval of at least 110 raw zero differences.

Verify the same mod-3 synchronized residue test on three pairs of 128-gap blocks: **(0,29), (82,121), (1827,1990)**. In each pair, if the raw phase difference is common to both blocks, the test forces it to be identically zero. Unknown starting residues in any nonroot block are both allowed. With two output defects, the recurrence relating raw differences 128 apart has right side supported at most 18 places to the left of either output defect. Hence:

- For j≥3840, the head pair is clean; use R_j XOR R_k.
- For j<3840 and k<15616, the tail pair is clean; use L_j XOR L_k.
- Otherwise, the middle pair is clean; use L_j XOR R_k. Each isolated L_j in this case fails mod 3 or 5 **before** the middle pair, before R_k can change any positions. Thus the entire mixed class fails.

In the forward case, run R_j alone until its first rejected reconstructed prime, at raw gap i. A second pulse can only repair that failure if k+110≤i. This screen needs no assumption that two displacements are independent. It leaves 328,088 direct forward replays. The backward part checks all 52,590,720 pairs in its stated rectangle, with early rejection; none survives. This proves completeness of the 432 forward survivors. The baseline true tape is known for this census, not a hidden set of query answers in a claimed online decoder.

## Integer classification and optimal extra wheel

Of 432 survivors, **430** have the two defective seed positions spaced exactly 128 apart. When k=j+128, the two causal inverses cancel past one period; the raw pulse polynomial reduces to (1+X)^18, giving exactly four edits at offsets 0, 2, 16 and 18 from raw index j+110. The other two cases have fault spacing 16 near the right boundary. All preserve the pre-seed wall and endpoint.

In 431 cases the *integer* seed differs at exactly the same two sites as its parity. One completion, with parity positions (224543,224671), changes ten integer seed cells from just four raw edits. This is a concrete interaction that parity cannot price. It is rejected by the final panel.

Factor every shifted reconstructed prime position that is composite. The resulting complete lists have a minimum hitting set of **14 added primes**, and among size-14 panels the least possible largest prime is **751**. One attaining set is

    {7, 11, 13, 17, 19, 29, 31, 41, 43, 71, 97, 107, 283, 751}.

This panel is in addition to 3 and 5. It applies to **two seed-parity changes** relative to the actual row, not to every completion of the coarse bins or to the separate same-parity bands used by the seed-from-scratch certificates. The one-bit census plus this result excludes every distinct seed parity at Hamming distance at most two from the actual seed under this wheel and these bins; it is not a minimum-distance claim between every pair of compatible alternatives.

For optimality, delete any guard list containing another list and remove a prime covered by a single other prime's incidence set (stable tie-break on identical incidence sets). Branch on the shortest remaining list, with any packing of disjoint lists as a lower bound. All branches for size at most 13 fail unrestricted. At size 14 they fail with every test prime ≤750. The replay reproduces both failures and the displayed upper bound; no least-prime heuristic is used for the lower bound.

## Replays

```js
const census=new Function(`const N=262144,P=128;
const F=new Uint8Array(4000001),p=[];for(let v=3;p.length<N+1;v+=2)if(!F[v]){p.push(v);for(let m=v*v;m<F.length;m+=2*v)F[m]=1;}
const a=p.slice(1).map((x,i)=>(x-p[i])/2), U=(1n<<128n)-1n;
function mask(b,qs){let out=0n;for(let i=0;i<128;i++){const j=b*P+i,v=p[j+1]+(a[j]%2?2:-2);if(qs.some(q=>v!==q&&v%q===0))out|=1n<<BigInt(i);}return out;}
const pairs=[];let first=null,best=null;
const B=Array.from({length:N/P},(_,b)=>mask(b,[3]));
for(let j=1;j<B.length;j++)for(let i=1;i<j;i++)if((B[0]|B[i]|B[j])===U){pairs.push([i,j]);if(!first)first=[i,j];}

function survives(B,unknown){
 const Q=3**B.length, seen=new Uint8Array(Q),dest=new Uint8Array(Q);
 let sol=[0];
 if(unknown){sol=[];for(let t=0;t<Q;t++)if(B.every((b,k)=>b===0?t%3===0:(p[b*128]+Math.floor(t/3**k)%3)%3!==0))sol.push(t);}
 // Include root offset 0 and no shifted value at root's initial prime 3.
 for(const q of sol)seen[q]=1;
 const widths=[];
 for(let i=0;i<128;i++){
   const out=[];for(const v of sol)for(let z=0;z<2;z++){
    let good=true,t=0;
    for(let k=0,e=1;k<B.length;k++,e*=3){const j=B[k]*128+i,d=a[j]%2?2:-2,x=(Math.floor(v/e)%3+3+z*d)%3;
       if((p[j+1]+x)%3===0){good=false;break;}t+=x*e;}
    if(good){if(!dest[t])out.push(t);dest[t]|=z?2:seen[v];}
   }
   for(const v of sol)seen[v]=0;
   for(const v of out){seen[v]=dest[v];dest[v]=0;}
   sol=out;widths.push(sol.length);
 }
 return [!sol.some(v=>seen[v]&2),Math.max(...widths)];
}

const d=110,len=N-d, switchAt=30*P;
let tail=null;
outer:for(let l=N/P-1;l>=N/P-300;l--)for(let h=l+1;h<N/P;h++)if(survives([l,h],true)[0]){tail=[l,h];break outer;}
if(!tail||tail[0]*P<=switchAt||!survives([0,29],true)[0])throw Error("no separate arbiter");
const pulse=Uint8Array.from({length:P},(_,r)=>+((((r+d-1)&(d-1))===d-1)));

let mid=null;
scan:for(let h=31;h<350;h++)for(let l=30;l<h;l++)if(survives([l,h],true)[0]){mid=[l,h];break scan;}
if(!mid||mid[1]>=tail[0])throw Error("mid");
const middleEnd=(mid[1]+1)*128;
const neg=Uint8Array.from(p,v=>v%15), step=Int8Array.from(a,x=>x%2?2:-2);
const bad=(i,c)=>(neg[i+1]+c)%3===0||(neg[i+1]+c)%5===0;
let raw=[];
function left(j,i){return +(i<=j)&&pulse[(j-i)&127];}
function right(j,i){return +(i>=j+d)&&pulse[(i-j-d)&127];}
function test(j,k,mode){
 let c=0,from=mode===2?j+d:0;
 for(let i=from;i<N;i++){
  const z=mode===0?(left(j,i)^left(k,i)):mode===1?(left(j,i)^right(k,i)):(right(j,i)^right(k,i));
  if(z)c+=step[i];if(bad(i,c))return i;
  if(mode===0&&i>=k&&c%15===0)return N;
 }
 return N;
}
for(let j=0;j<switchAt;j++)if(test(j,N+1,1)>=mid[0]*128)throw Error("early left not killed before middle");
let counts=[0,0], n=[0,0],endpoint=[],survivors=[];
for(let j=0;j<switchAt;j++)for(let k=j+1;k<middleEnd;k++){
 n[0]++;if(test(j,k,0)<N)continue;
 counts[0]++;survivors.push([j,k,0]);
}
for(let j=switchAt;j<len;j++){
 const R=test(j,N+1,2);
 for(let k=j+1;k<len&&k+d<=R;k++){
  n[1]++;if(test(j,k,2)<N)continue;
  counts[1]++;survivors.push([j,k,2]);
 }
}
for(const [j,k,mode] of survivors){let sum=0;
 for(let i=mode===0?0:j+d;i<N;i++)if(mode===0?left(j,i)^left(k,i):right(j,i)^right(k,i))sum+=step[i];
 if(!sum)endpoint.push([j,k,mode]);
}
return {mid,middleEnd,n,counts,survivors:survivors,total:survivors.length,endpoint:endpoint,endCount:endpoint.length};`)();
if(census.total!==432||census.endCount!==432)throw Error(census);
const checked=new Function("survivors",`const N=262144,P=128;
const F=new Uint8Array(4000001),p=[];for(let v=3;p.length<N+1;v+=2)if(!F[v]){p.push(v);for(let m=v*v;m<F.length;m+=2*v)F[m]=1;}
const a=p.slice(1).map((x,i)=>(x-p[i])/2), U=(1n<<128n)-1n;
function mask(b,qs){let out=0n;for(let i=0;i<128;i++){const j=b*P+i,v=p[j+1]+(a[j]%2?2:-2);if(qs.some(q=>v!==q&&v%q===0))out|=1n<<BigInt(i);}return out;}
const pairs=[];let first=null,best=null;
const B=Array.from({length:N/P},(_,b)=>mask(b,[3]));
for(let j=1;j<B.length;j++)for(let i=1;i<j;i++)if((B[0]|B[i]|B[j])===U){pairs.push([i,j]);if(!first)first=[i,j];}

function survives(B,unknown){
 const Q=3**B.length, seen=new Uint8Array(Q),dest=new Uint8Array(Q);
 let sol=[0];
 if(unknown){sol=[];for(let t=0;t<Q;t++)if(B.every((b,k)=>b===0?t%3===0:(p[b*128]+Math.floor(t/3**k)%3)%3!==0))sol.push(t);}
 // Include root offset 0 and no shifted value at root's initial prime 3.
 for(const q of sol)seen[q]=1;
 const widths=[];
 for(let i=0;i<128;i++){
   const out=[];for(const v of sol)for(let z=0;z<2;z++){
    let good=true,t=0;
    for(let k=0,e=1;k<B.length;k++,e*=3){const j=B[k]*128+i,d=a[j]%2?2:-2,x=(Math.floor(v/e)%3+3+z*d)%3;
       if((p[j+1]+x)%3===0){good=false;break;}t+=x*e;}
    if(good){if(!dest[t])out.push(t);dest[t]|=z?2:seen[v];}
   }
   for(const v of sol)seen[v]=0;
   for(const v of out){seen[v]=dest[v];dest[v]=0;}
   sol=out;widths.push(sol.length);
 }
 return [!sol.some(v=>seen[v]&2),Math.max(...widths)];
}

const d=110,len=N-d, switchAt=30*P;
let tail=null;
outer:for(let l=N/P-1;l>=N/P-300;l--)for(let h=l+1;h<N/P;h++)if(survives([l,h],true)[0]){tail=[l,h];break outer;}
if(!tail||tail[0]*P<=switchAt||!survives([0,29],true)[0])throw Error("no separate arbiter");
const pulse=Uint8Array.from({length:P},(_,r)=>+((((r+d-1)&(d-1))===d-1)));

const S=[...Array(N).keys()];const A=[Uint16Array.from(a)];
for(let d=1;d<=110;d++){const prev=A[d-1], row=new Uint16Array(prev.length-1);for(let j=0;j<row.length;j++)row[j]=Math.abs(prev[j]-prev[j+1]);A.push(row);}
function pack(j,k){let l=j+110,r=k+110, q=A[0].slice(l,r+128);for(let i=l;i<l+q.length;i++)if(pulse[(i-l)&127]^(i>=r?pulse[(i-r)&127]:0)){q[i-l]+=a[i]%2?1:-1;}
const mods=[];let diffs=[],err=0;
for(let t=1;t<=110;t++){
 const l1=Math.max(0,l-1),r1=Math.min(A[t].length-1,l+q.length-1),out=new Uint16Array(r1-l1+1);
 for(let i=l1;i<=r1;i++)out[i-l1]=Math.abs((i<l?A[t-1][i]:q[i-l])-(i+1>=l+q.length?A[t-1][i+1]:q[i+1-l]));
 if(l1===0&&out[0]>1)err++;
 l=l1;q=out;
}
for(let i=0;i<q.length;i++)if(q[i]!==A[110][l+i])diffs.push(l+i);
return [err,diffs];
}
function factors(x){const z=[],v=x;for(let q=2;q*q<=x;q++)if(x%q===0){z.push(q);while(x%q===0)x/=q;}if(x>1&&x<v)z.push(x);return z;}
const items=survivors.map(([j,k])=>{
 let c=0, raw=[], primes=[], l=j+110,r=k+110;
 for(let i=l;i<N;i++){if(pulse[(i-l)&127]^(i>=r?pulse[(i-r)&127]:0)){raw.push(i);c+=a[i]%2?2:-2;}
 if(c)primes.push(...factors(p[i+1]+c));
 if(i>=r+127&&c===0)break;}
 return {j,k,raw,guard:[...new Set(primes)].sort((a,b)=>a-b),integer:pack(j,k)};
});
const sizes={};for(const x of items){const s=[x.k-x.j,x.raw.length,x.integer[0],x.integer[1].length].join(',');sizes[s]=(sizes[s]??0)+1;}
const no=items.filter(x=>!x.guard.length), singleton=[...new Set(items.filter(x=>x.guard.length===1).flatMap(x=>x.guard))].sort((a,b)=>a-b);
let rest=items.filter(x=>!x.guard.some(p=>singleton.includes(p)));const order=[];
while(rest.some(x=>x.guard.length)){const m=new Map();for(const x of rest)for(const p of x.guard)m.set(p,(m.get(p)??0)+1);const [p,n]=[...m].sort((a,b)=>b[1]-a[1]||a[0]-b[0])[0];order.push([p,n]);rest=rest.filter(x=>!x.guard.includes(p));}
return {sizes,no:no.slice(0,5),nocount:no.length,singleton,order,items};`)(census.survivors);
console.log(checked.sizes);
function normalize(L){const c=[...new Map(L.map(a=>[a.join(),a])).values()].sort((a,b)=>a.length-b.length);let z=[];for(const r of c)if(!z.some(a=>a.every(p=>r.includes(p))))z.push(r);return z;}
function solve(rows,cap,upper=30){
 let L=normalize(rows.map(a=>a.filter(p=>p<=cap)));if(L.some(a=>!a.length))return null;
 let universe=new Set(L.flat());const incidence=new Map();for(const p of universe)incidence.set(p,L.reduce((m,a,i)=>a.includes(p)?m|(1n<<BigInt(i)):m,0n));
 const ps=[...universe].sort((a,b)=>a-b);const retain=ps.filter(p=>!ps.some(q=>p!==q&&(incidence.get(p)&incidence.get(q))===incidence.get(p)&&(incidence.get(p)!==incidence.get(q)||q<p)));
 const allow=new Set(retain);L=normalize(L.map(a=>a.filter(p=>allow.has(p))));
 let best=null;const memo=new Map();
 function run(L,picked){
  if(!L.length){if(picked.length<=upper){best=picked;upper=picked.length-1;}return;}
  if(picked.length>=upper+1)return;
  const key=L.map(x=>x.join(",")).join("|");if((memo.get(key)??Infinity)<=picked.length)return;memo.set(key,picked.length);
  const used=new Set();let lb=0;for(const a of L)if(!a.some(x=>used.has(x))){lb++;a.forEach(x=>used.add(x));}
  if(lb+picked.length>upper)return;
  const cnt=new Map();for(const a of L)for(const p of a)cnt.set(p,(cnt.get(p)??0)+1);
  for(const p of L[0].slice().sort((p,q)=>cnt.get(q)-cnt.get(p)))run(L.filter(a=>!a.includes(p)),[...picked,p]);
 }run(L,[]);return best?.sort((a,b)=>a-b)??null;
}

const guards=checked.items.map(x=>x.guard);
if(solve(guards,Infinity,13)!==null||solve(guards,750,14)!==null)throw Error("minimum");
const panel=solve(guards,751,14);
if(panel?.length!==14||!guards.every(L=>L.some(p=>panel.includes(p))))throw Error(panel);
console.log(panel);
```
