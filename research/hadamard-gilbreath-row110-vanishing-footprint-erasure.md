# Certify the 262,144-gap row-110 seed by packing vanishing footprints

The [row-110 backward quotas](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) need only the odd-index binary lane, the cap 2 on the even-index lane and the parities. The [sparse coarse reads](https://github.com/eliottcassidy2000/math/blob/716d7bbb08a633b485c4b42fd8cb24cfec9e4099/research/littlewood-gilbreath-certify-binary-seed-with-sparse-unread-raw-gaps.md) separate nominal input cones or enumerate their overlaps. Instead, separate the cells where changes **actually** persist.

In the rooted prime half-gap prefix from 3 through 3,681,151, take the 35,893 raw indices chosen by the replay below. For each keep the four-wide band starting at 3,7,11,… and its parity. The other raw entries remain exact. There are two possible positive values at every marked site. **All 2^35893 joint assignments** preserve the normalized leading wall through row 110, the odd-index binary lane and the even-index cap 2 at row 110. No extra seed heights are needed; the two-bit toll certifies the entire row 128 as binary and preserves the wall on the way. All but one accepted toggle can be shown to die before row 110.

## Proof of the footprint rule

Choose a reference completion and replay each named toggle alone. Its footprint at time t consists only of the cells differing from reference. Two toggles may be packed if for every t before the target row, their footprints have distance at least two in the row, meaning no update pair sees both. The simultaneous replay at every cell is then either reference or the appropriate single-toggle replay: this follows by induction since an update reads two consecutive parents. The terminal footprints are disjoint as a consequence. Vanishing footprints can be dropped permanently. Thus the wall and seed caps can be verified against the reference and the individual replays, in place of a joint enumeration. Neighbor checks in the greedy search enforce exactly this sufficient pairwise rule.

Importantly, verification can use the **lower of the two permitted values** at every marked site without knowing the original choices. Changing the reference by any subset of accepted toggles does not change any individual footprint: each accepted perturbation has the same two cell values, with their roles reversed at its affected cells if that toggle is included in the new reference. The replay verifies this with a second pass on the lower-value reference. Selecting the set in this experiment uses the actual prime prefix; checking the resulting certificate needs no exact marked magnitudes. This is a finite certification, not a rule ensuring future seed renewal.

```js
function conePack(N=262144,d=110,C=2,K=0,reverse=true,lane=1, offered=null){
  const sieve=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
  for(let i=2;i<sieve.length&&P.length<N+2;i++)if(!sieve[i]){
    P.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;
  }
  const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),B=[A];
  const marked=offered?new Set(offered):null;
  if(marked)for(const j of marked){const g=A[j];if(g<3)throw Error('invalid band');A[j]=g-((g-3)&2);}
  for(let t=0;t<d;t++){
    if(B[t][0]>1)throw Error("wall");
    B.push(B[t].slice(1).map((v,i)=>Math.abs(v-B[t][i])));
  }
  if(B[d].some((v,i)=>v>((i&1)!==lane?C:1)))throw Error("seed");
  const alt=g=>3+4*Math.floor((g-3)/4)+((g-3)&1)+((g-3)&2?0:2);
  const used=B.map(r=>new Uint8Array(r.length));
  const path=new Int32Array((d+1)*(d+2)/2),times=path.slice();
  const F=[],deaths=Array(d+2).fill(0);
  let u=new Uint16Array(d+2),v=u.slice(),blocked=0,rejected=0,attempts=0;
  for(let j=reverse?N-1:d+2*K;reverse?j>=d+2*K:j<N;reverse?j--:j++){
    if(A[j]<3||(marked&&!marked.has(j)))continue;
    attempts++;
    u[0]=alt(A[j]);let left=j,right=j,n=0,ok=true,t=0;
    for(;t<=d&&left<=right;t++){
      let a=Infinity,b=-1;
      const r=B[t],m=used[t];
      for(let i=left;i<=right;i++)if(u[i-left]!==r[i]){
        if(t<d&&(m[i]||m[i-1]||m[i+1])){ok=false;blocked++;break;}
        if((i===0&&u[i-left]>1)||(t===d&&((i&1)!==lane?(u[i-left]>C||(i<2*K&&u[i-left]!==r[i])):u[i-left]>1))){ok=false;rejected++;break;}
        path[n]=i;times[n++]=t;a=Math.min(a,i);b=i;
      }
      if(!ok||b<0||t===d)break;
      const L=Math.max(0,a-1),R=Math.min(b,r.length-2);
      for(let i=L;i<=R;i++){
        const x=i>=left&&i<=right?u[i-left]:r[i],y=i+1>=left&&i+1<=right?u[i+1-left]:r[i+1];
        v[i-L]=Math.abs(y-x);
      }
      [u,v]=[v,u];left=L;right=R;
    }
    if(ok){F.push(j);deaths[t]++;for(let i=0;i<n;i++)used[times[i]][path[i]]=1;}
  }
  // Two-bit envelope; no actual even-lane seed heights enter.
  let a=B[d].filter((_,i)=>(i&1)!==lane).map(x=>C-((C^x)&1));
  let e=B[d].filter((_,i)=>(i&1)===lane);
  for(let t=0;t<9;t++){
    if(a[0]>Math.min(1+e[0],lane?1:Infinity))throw Error("envelope wall");
    a=a.slice(1).map((y,i)=>{const x=a[i],g=e[i+1-lane];return Math.max((x^y)&1,x-g-(g^(y&1)),y-g-(g^(x&1)));});
    e=e.slice(1).map((y,i)=>y^e[i]);
  }
  if(a.some(v=>v>1))throw Error("not binary by deadline");
  // Independent full replay of three particular members of the certified family.
  for(let test=0;test<3;test++){
    const row=A.slice();
    F.forEach((j,i)=>{if(test===0||(i&1)===test-1)row[j]=alt(A[j]);});
    for(let t=0;t<=128;t++){
      if(row[0]>1)throw Error("replay wall");
      if(t===d&&row.subarray(0,N-t).some((x,i)=>x>((i&1)!==lane?C:1)))throw Error("replay seed");
      if(t===128&&row.subarray(0,N-t).some(x=>x>1))throw Error("replay deadline");
      for(let i=0;i<N-t-1;i++)row[i]=Math.abs(row[i+1]-row[i]);
    }
  }
  if(marked&&F.length!==marked.size)throw Error('some offered marks failed');
  const sorted=F.slice().sort((a,b)=>a-b);
  return {N,prime:P.at(-1),d,attempts,blocked,rejected,marks:F.length,early:deaths.slice(0,d).reduce((a,b)=>a+b,0),F:sorted,deaths};
}
const result=conePack();
if(result.prime!==3681151||result.marks!==35893||result.early!==35892)throw Error("unexpected mark bank");
const coarse=conePack(262144,110,2,0,true,1,result.F);
if(coarse.marks!==35893||!coarse.F.every((j,i)=>j===result.F[i]))throw Error("canonical reference mismatch");
```
