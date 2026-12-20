# Recover the whole row-110 seed with 35,832 raw magnitudes unread

Starting with the first 262,144 normalized odd-prime half-gaps through **3,681,151**, keep only the four-wide band and parity at **35,832** selected raw sites. Keep all other raw values exact. Every one of the **2^35,832** completions has **the identical entire row 110**, not merely the same binary lane or a shared cap. Each also preserves the leading wall, and the common continuation is completely binary at row **112**. On the first 65,536 half-gaps through 821,651 the same method leaves **9,569** raw magnitudes unread and recovers the entire row 72, with common binary reset at 94.

This strengthens [a sparse-cone verification](https://github.com/eliottcassidy2000/math/blob/716d7bbb08a633b485c4b42fd8cb24cfec9e4099/research/littlewood-gilbreath-certify-binary-seed-with-sparse-unread-raw-gaps.md) by allowing input cones to overlap. For comparison, [paired-sum erasure](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) uses a different form of coarse information, and [the backward quota](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) starts once a seed lane and cap are known.

## A gluing rule on the affected cells, not the light cones

Fix a canonical completion of the raw boxes (here choose the lower entry at every selected site). For each possible single-site change, compute only the cells different from the canonical triangle. The changed patch on each row lies in its minimal covering interval. Keep a collection of changes with these two properties:

1. At each time before the seed, intervals belonging to distinct changes are separated by at least one unchanged cell. Equivalently no two patches provide parents to the same next-row cell.
2. Every patch has died by the prescribed seed row.

Any subset of selected changes then gives exactly the **union of its individual patches**. Induct on the rows: a cell can see two canonical parents, or see changed parents from just one patch, so it agrees with the appropriate individual tape. This argument does not assume any independence between cone values. It proves equality of the full seed row. All widened gaps are beyond the initial leading cone (indices>d), so the leading column up to the seed is also exactly the canonical one.

The greedy construction scans addresses in order and retains the rightmost changed address on every row, rejecting a new patch if it would touch that frontier or survive to the seed. The allocation is not claimed optimal. Although the experiment selects its bank against the actual prime tape, the **verifier never reads the exact values at selected sites**: it receives the mask and bands, uses the lower representative, and checks all isolated alternate patches on that completion. This is a certificate from the supplied coarse data, not an adaptive measurement method for discovering the mask without prior full observations.

## Replay

```js
function glue(N,d){
 const sie=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),ps=[];
 for(let p=2;p<sie.length&&ps.length<N+2;p++)if(!sie[p]){ps.push(p);for(let k=p*p;k<sie.length;k+=p)sie[k]=1;}
 const R=[Uint8Array.from({length:N},(_,i)=>{const g=(ps[i+2]-ps[i+1])/2;if(g>253)throw Error('input cap');return g;})];
 for(let t=1;t<=d;t++){const old=R[t-1],row=Uint8Array.from({length:old.length-1},(_,i)=>Math.abs(old[i+1]-old[i]));R.push(row);}
 const front=new Int32Array(d).fill(-2),last=new Int32Array(d),V=new Uint8Array(d+2),W=new Uint8Array(d+2);const choices=[],hist=[];let conflict=0,survive=0;
 if(R.some((v,t)=>t<=d&&v[0]>1))throw Error('baseline wall');
 for(let j=d+1;j<N;j++){
  const orig=R[0][j];if(orig<=2)continue;
  const z=3+4*Math.floor((orig-3)/4)+((orig-3)&1),alt=z===orig?z+2:z;
  if(j<=front[0]+1){conflict++;continue;}
  V[0]=alt;let from=j,to=j;last.fill(-1);last[0]=j;
  let t=0,ok=true,gone=false;
  for(;t<d;t++){
   const l=from-1,r=Math.min(to,N-t-2),a=R[t],b=R[t+1];
   let start=r+1,end=l-1;
   for(let k=l;k<=r;k++){
    const x=k===from-1?a[k]:V[k-from],y=k===to?a[k+1]:V[k+1-from];
    const v=Math.abs(x-y);W[k-l]=v;
    if(v!==b[k]){if(start===r+1)start=k;end=k;}
   }
   if(end<start){gone=true;break;}
   if(t+1<d&&start<=front[t+1]+1){ok=false;conflict++;break;}
   V.set(W.subarray(start-l,end-l+1),0);from=start;to=end;
   if(t+1<d)last[t+1]=end;
  }
  if(!ok)continue;
  if(!gone){survive++;continue;}
  choices.push(j);hist[t+1]=(hist[t+1]??0)+1;
  for(let k=0;k<d;k++)if(last[k]>=0)front[k]=last[k];
 }
 return {N,d,prime:ps.at(-1),choices,raw:R[0],seed:R[d]};
}
function bands(g){const x=3+4*Math.floor((g-3)/4)+((g-3)&1);return [x,x+2];}
// Irreversibly encode selected sites as bands before verification.
function encode(raw,selected){
 const low=raw.slice(),hi=new Uint8Array(raw.length);
 for(const j of selected){[low[j],hi[j]]=bands(raw[j]);}
 return {low,hi};
}
function verify({low,hi},d){
 const N=low.length,R=[low],selected=[];
 for(let i=0;i<N;i++)if(hi[i])selected.push(i);
 for(let t=1;t<=d;t++)R.push(Uint8Array.from({length:N-t},(_,i)=>Math.abs(R[t-1][i+1]-R[t-1][i])));
 const front=new Int32Array(d).fill(-2),last=new Int32Array(d),V=new Uint8Array(d+2),W=new Uint8Array(d+2);
 if(R.some(v=>v[0]>1))throw Error("rooted prefix");
 for(const j of selected){
  if(j<=d||j<=front[0]+1)throw Error("initial patch collision");
  V[0]=hi[j];let from=j,to=j;last.fill(-1);last[0]=j;
  let gone=false;
  for(let t=0;t<d;t++){
   const l=from-1,r=Math.min(to,N-t-2),a=R[t],b=R[t+1];
   let start=r+1,end=l-1;
   for(let k=l;k<=r;k++){
    const x=k===from-1?a[k]:V[k-from],y=k===to?a[k+1]:V[k+1-from],v=Math.abs(x-y);
    W[k-l]=v;
    if(v!==b[k]){if(start===r+1)start=k;end=k;}
   }
   if(end<start){gone=true;break;}
   if(t+1<d&&start<=front[t+1]+1)throw Error("patch collision");
   V.set(W.subarray(start-l,end-l+1),0);from=start;to=end;
   if(t+1<d)last[t+1]=end;
  }
  if(!gone)throw Error("patch survives to seed");
  for(let k=0;k<d;k++)if(last[k]>=0)front[k]=last[k];
 }
 return R[d];
}
for(const [N,d,k] of [[65536,72,9569],[262144,110,35832]]){
 const a=glue(N,d),q=verify(encode(a.raw,a.choices),d);
 if(a.choices.length!==k||q.some((x,i)=>x!==a.seed[i]))throw Error("coarse certificate");
 let v=q,t=d;while(v.some(x=>x>1)){v=Uint8Array.from({length:v.length-1},(_,i)=>Math.abs(v[i+1]-v[i]));t++;if(v[0]>1)throw Error('wall');}
 if(t!==(N===262144?112:94))throw Error('binary reset '+t);
}
```
