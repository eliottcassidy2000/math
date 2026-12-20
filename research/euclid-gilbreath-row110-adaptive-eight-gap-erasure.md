# The exact row-110 Gilbreath seed survives 54,920 coarsened raw magnitudes

On the first 262,144 odd-prime half-gaps, through 3,681,151, **54,920 individual raw magnitudes can be replaced by two-value bands simultaneously**, with no assumptions about their choices beyond the bands. Every completion preserves the *entire original row 110*, not just its binary lane and cap 2. It also preserves the earlier leading wall. [Heraclitus's seed transfer](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) then certifies the wall and a fully binary row by 128.

**Measurement model.** A band is one of {1,3}, {2,4}, {5,7}, {6,8}, and so on: keep the raw four-wide bin and its parity, not which of the two magnitudes occurred. Keep exact readings at the other 207,224 positions. The deterministic group list below is found offline from the prime prefix; its certificate is universal over the resulting coarser data, not a claim that this list can be designed without an offline reference tape.

## Why the local checks combine

Take a block of eight consecutive raw sites starting at k. Starting from a reference completion, test all 255 nonreference assignments (the reference is checked globally). At depth t all differences are confined to the interval [k−t,k+7], clipped to the row. Inside that interval keep distinct reachable words; outside it the reference is exact. A state equal to the reference across the interval can be discarded, since all its successors coincide. Let d be the first depth at which **every** branch has returned to the reference, with the earlier leading wall checked on every branch.

Schedule the next block at k+8+d or later. Its first site is separated from the previous block's last site by at least d+1, so no cone can contain sites of both through depth d. By depth d the left block has already disappeared. For each successive layer, perturbations from distinct live blocks therefore cannot meet in a parent pair before one has disappeared. Induction proves that an arbitrary simultaneous completion yields just the isolated-block perturbations up to their extinction. This justifies adaptive spacing, rather than insisting that every pair of raw blocks be spaced for the full 110 layers.

## Exact run and replay

Starting the scan at zero-based raw position 10, there are **6,865 accepted groups**, with maximal extinction depth 108. Only starts 118519, 118520 and 118521 are skipped. For example, the first starts and extinction depths are (10,11), (29,16), (53,13), (74,10), (92,16), (116,17). The groups guarantee the exact same 262,034-entry row 110. A separate forward execution of the two-bit envelope, forgetting the exact even-lane heights at row 110, gives surviving cap-two site counts 65486,16241,4035,998,230,55,13,4,1,0 at every second row through 128.

```js
const N=262144,D=110,K=8,L=3900000;
const S=new Uint8Array(L),P=[];
for(let i=2;i<L&&P.length<N+2;i++)if(!S[i]){
 P.push(i);for(let j=i*i;j<L;j+=i)S[j]=1;
}
if(P.at(-1)!==3681151)throw Error("prime");
const R=[Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2)];
if(Math.max(...R[0].slice(0,65536))>253||R[0].some(x=>x>253))throw Error("range");
for(let d=1;d<=D;d++){
 const z=R.at(-1);
 R.push(Uint8Array.from({length:z.length-1},(_,i)=>Math.abs(z[i+1]-z[i])));
}
if(R.some(a=>a[0]>1)||R[D].some((a,i)=>a>((i&1)?1:2)))throw Error("reference seed");
function lifetime(k){
 let Q=[];
 for(let m=1;m<(1<<K);m++)Q.push(Uint8Array.from({length:K},(_,j)=>{
  const x=R[0][k+j], r=x%4;
  return (m>>j&1)?x+(r===0||r===3?-2:2):x;
 }));
 for(let d=1;d<=D;d++){
  const l=Math.max(0,k-d),r=Math.min(k+K-1,N-d-1);
  const oldl=Math.max(0,k-d+1),oldr=Math.min(k+K-1,N-d);
  const V=[],H=new Set();
  for(const a of Q){
   const v=new Uint8Array(r-l+1);let diff=false;
   for(let j=l;j<=r;j++){
    const u=j<oldl?R[d-1][j]:a[j-oldl];
    const b=j+1>oldr?R[d-1][j+1]:a[j+1-oldl];
    const c=Math.abs(b-u);
    if(j===0&&c>1)return 0;
    v[j-l]=c;diff||=c!==R[d][j];
   }
   if(diff){const key=String.fromCharCode(...v);if(!H.has(key)){H.add(key);V.push(v);}}
  }
  if(!V.length)return d;Q=V;
 }
 return 0;
}
let out=[],fail=[],max=0;
for(let k=10;k<=N-K;){
 const d=lifetime(k);
 if(d){out.push([k,d]);max=Math.max(max,d);k+=K+d;}
 else {fail.push(k);k++;}
}
if(out.length!==6865||max!==108||fail.join()!=="118519,118520,118521")
 throw Error([out.length,max,fail]);
```

**Why it matters that the bands preserve parity.** The row-110 parity word plus the first 110 leading bits reconstruct every raw parity: one XOR row and the preceding row's leftmost bit determine that preceding row by prefix sums. Thus a certificate of this full target cannot leave any independent raw parity unresolved. The 54,920 savings are in exact magnitude, not claimed information-free gaps.

This is finite, rooted robustness, not an asymptotic renewal proof.
