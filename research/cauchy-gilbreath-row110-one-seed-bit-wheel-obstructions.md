# All one-bit row-110 seed changes on the rooted coarse tape

On the first 262,144 prime half-gaps after 3, retain only the opposite-parity pairs {1,2}, {3,4}, {5,6}, … and the starting prime 3. Among **all** completions passing mod 3, exactly three have a row-110 parity word differing from the true seed at exactly one position. All three also keep the earlier wall and alter only that one **integer** seed cell. Divisibility by **5** rejects all three. With the endpoint at 3,681,151 retained, the first two alternatives still survive mod 3. This is a unit-distance exclusion around the actual seed, not a theorem for all feasible seed words and not one-error correction (which would also need distance-two checks).

| Changed zero-based seed column | Raw sites changed | Endpoint displacement | One rejected position at mod 5 |
|---:|---:|---:|---:|
| 261966 | 4 | 0 | 3,680,365 |
| 262025 | 2 | 0 | 3,681,035 |
| 262031 | 2 | +4 | 3,681,155 |

The full rejection lists intersect in {5} alone. In particular mod 5 is the unique single added prime that covers the mod-3 survivors; this remains true with the endpoint check because the first two lists intersect in {5}. Both exact integer replays and the full factor lists are below.

## Why there is only one candidate per changed seed bit

Let z_i be the binary difference between two raw tapes. If their seed parity words differ just at j, then (1+S)^110 z = e_j. Multiplying by (1+S)^18 gives

    z_i XOR z_(i+128) = ((1+S)^18 e_j)_i.

The right side is supported at i=j, j−2, j−16, j−18, where they lie in the finite range. Outside this short interval, successive 128-gap blocks have identical raw flip words.

Use the [two-track mod-3 test](https://github.com/eliottcassidy2000/math/blob/d63ee74394b3671c918dab32bb6ab06d6491f965/research/cauchy-gilbreath-row110-recover-raw-parity-two-track-mod3.md) in two separated pairs of block indices: (0,29) and (1827,1990). The second pair allows either residue at **both** initial positions, not extra measured anchors. Each pair accepts only the zero common flip word when its two blocks share a phase. If j≥3840, the head pair shares a phase and kills it. If j<3840, the tail pair shares a phase and kills that one. For head-right or tail-left propagation, even just 110 consecutive zero raw differences suffice: the order-110 recurrence has first and last coefficients one, and it fixes all positions in both directions.

From the head, the unique candidate is zero before index j+110 and thereafter has coefficients binom(109+r,109) mod 2 at index j+110+r. From the tail it is zero after j and has the same coefficients at j−r. This is the formal series (1+X)^−110, or follows by convolution. The coefficients have period 128; Lucas’s theorem checks each using (r+109) AND 109. At a toggled position the raw pair prescribes a unique replacement. The reconstructed prime positions then follow by keeping the signed cumulative gap displacement. Stop at its first mod-3 failure. The scan rejects 262,031 of the 262,034 possible named faults; no more than 273 positions after the start of any arithmetic replay are needed. For the three survivors, exact integer replay gives the table above and binary row 112.

This is the output-side counterpart of [Lagrange’s joint wheel panel](https://github.com/eliottcassidy2000/math/blob/e76e009db21503a0bdee9fccde71c58a0940eac3/research/lagrange-gilbreath-shared-wheel-191-seams-and-global-two-edits.md): the restriction here is one **seed** disagreement, not two **raw** edits. [Hadamard’s unconditional injectivity on the mod-3 family](https://github.com/eliottcassidy2000/math/blob/b764de413d3cb5269a74caaf0067cfced93ef5eb/research/hadamard-gilbreath-mod3-bins-global-seed-injectivity.md) treats equality of two seeds; the three integer witnesses show that injectivity does not separate neighboring words.

### Atlas and archive

- The atlas [sparse-exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging) suggests isolating the defect before pricing arithmetic. Here separation is exact; no summability assumption from that card is needed.
- [Persistent-fault localization](https://github.com/eliottcassidy2000/math/commit/328c7b0e628ecd9acc71ea6c3a11621bb400b3ce) motivates counting errors on the observed row separately from errors on raw labels. Its pooled-report graph and prices do not transfer.
- [q-adic prefix collision spectrum](https://github.com/eliottcassidy2000/math/commit/21c916f731b5a774f8338fde78e1bb1d3e0cfb16) keeps plateau support separate from indexed multiplicity. Here a short impulse makes long flat phase runs; finite recurrence is the reason, not an asymptotic occupancy law.
- [Two-far lonely-runner curvature](https://github.com/eliottcassidy2000/math/commit/e36a360809b668131bcb4ec547d368b7cddc2e5a) distinguishes separation of carrier supports from independence of observables. Here two far arithmetic tests are synchronized by an identical phase, so one must not multiply independent success probabilities.

## Replays (JavaScript)

```js
let a=new Function(`const N=262144,P=128;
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
const survivors=[], rejected=[0,0];
let maxInspected=0;
for(let j=0;j<len;j++){
 const forward=j>=switchAt;
 let c=0,failed=false,from=forward?j+d:0,i=from;
 for(;i<N;i++){
   const mark=forward?pulse[(i-from)&127]:i<=j?pulse[(j-i)&127]:0;
   if(mark)c+=a[i]%2?2:-2;
   if((p[i+1]+c)%3===0){failed=true;break;}
 }
 maxInspected=Math.max(maxInspected,i-from+Number(failed));
 if(failed)rejected[+forward]++;else survivors.push([j,c]);
}
return {tail,anchor:tail.map(b=>p[b*P]),rejected,survivors,maxInspected};`)();
if(JSON.stringify(a.survivors)!=="[[261966,0],[262025,0],[262031,4]]")throw Error(a);
console.log(a);
let b=new Function(`const N=262144,P=128;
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

function fold(x){let w=-1;for(let t=0;t<d;t++){if(x[0]>1&&w<0)w=t;const y=new Uint16Array(x.length-1);for(let k=0;k<y.length;k++)y[k]=Math.abs(x[k]-x[k+1]);x=y;}return [x,w];}
const [row]=fold(Uint16Array.from(a)),results=[];
for(const j of [261966,262025,262031]){
 let c=0, changes=[], scores={},b=Uint16Array.from(a);
 for(let i=j+d;i<N;i++){
  if(pulse[(i-j-d)&127]){const e=a[i]%2?1:-1;b[i]+=e;c+=2*e;changes.push([i,a[i],b[i]]);}
  for(let q of [5,7,11,13,17,19,23,29,31,37,41,43,47])if((p[i+1]+c)%q===0&&!scores[q])scores[q]=[i+1,p[i+1]+c];
 }
 const [y,w]=fold(b), diff=[];for(let i=0;i<row.length;i++)if(y[i]!==row[i])diff.push([i,row[i],y[i]]);
 let last=y,k=d;while(last.some(v=>v>1)&&k<128){const n=last.slice(1).map((v,i)=>Math.abs(v-last[i]));last=n;k++;}
 results.push({j,changes,scores,w,diff,reset:k});
}return results;`)();console.log(b);
let c=new Function(`const N=262144,P=128;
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

const out=[];for(const j of [261966,262025,262031]){
 let c=0,lists=[];
 for(let i=j+d;i<N;i++){
  if(pulse[(i-j-d)&127])c+=a[i]%2?2:-2;
  if(c===0)continue;
  const y=p[i+1]+c;let m=y, fac=[];
  for(let q=2;q*q<=m;q++)if(m%q===0){fac.push(q);while(m%q===0)m/=q;}
  if(m>1&&m<y)fac.push(m);
  if(fac.length)lists.push([i+1,y,fac]);
 }
 out.push({j,lists,guards:[...new Set(lists.flatMap(x=>x[2]))].sort((a,b)=>a-b)});
}return out;`)();console.log(c);
```
