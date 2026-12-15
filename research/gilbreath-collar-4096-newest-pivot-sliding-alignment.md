# A newest-pivot elimination certifies all 4,096 collar alignments

The [overlap certificate](https://github.com/eliottcassidy2000/math/commit/4a36342c050a4197e3394d49dcf5734f694af669) uses one tall matrix to verify all alignments, and deliberately makes every 2P-column read independent. For the [actual terminal collar argument](https://github.com/eliottcassidy2000/math/commit/553ccdf342bafe22a2dbc7088467ec8948597472), only the P consecutive columns at each of P phases are required. One exact *sliding* elimination certifies those windows with just about P rows. This does not claim arbitrary independent shifts of individual columns in the shorter matrix.

Let c_j be the column (b_{iP+j})_(0≤i<R) of anchored half-gap parities, 0≤j≤2P−2. Insert columns in increasing order, associating each active pivot vector with a time label. To cancel an occupied highest pivot, keep the **more recent** of the two vectors in that pivot location, and continue eliminating their sum with the older label; use an empty location to stop. If the sum vanishes no extra pivot is stored. For every cutoff j₀, the stored pivots whose labels are ≥j₀ form a basis for the span of the already-inserted columns at positions ≥j₀. Indeed each swap or elimination replaces the older vector by its sum with a newer one; if both are above a given cutoff this preserves their span, and if only the newer one is above it that vector is unchanged. Zero vectors may be dropped. Pivot vectors remain independent by their leading positions. Therefore at each endpoint j≥P−1 simply count labels ≥j−P+1 to get that window's exact rank. It is a single elimination, with no separate rank run per phase.

## Exact prime replay

| Width P | Rows R | Sufficient anchored depth D=(R+1)P | Minimum rank | Last prime generated |
|---:|---:|---:|---:|---:|
| 32 | 44 | 1,440 | 32 | 12,041 |
| 1,024 | 1,088 | 1,115,136 | 1,024 | 17,396,963 |
| 4,096 | 4,160 | 17,043,456 | 4,096 | 315,459,643 |

It follows unconditionally that at a hypothetical first failure of depth d≥17,043,456 and final height h, the terminal section of every row e<4096 contains at least ceil((4096−e−(h mod 2))/2) odd entries. Row 32 in particular must contain at least **2,032**. An odd first failure cannot reach the final even plateau before row **4,096**. These are necessary conditions at *later* depths using a finite anchored prime input. There is no exhaustive claim about the wall up to that depth, nor exclusion of a late mixed-parity plateau.

```js

function scan(P,R){
 const D=(R+1)*P, N=D+2, X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+2));
 const mem=new Uint32Array((X>>>6)+1), b=new Uint8Array(D);
 for(let j=3;j*j<=X;j+=2)if(!(mem[j>>6]&(1<<((j>>1)&31)))){
  const z=j*j;for(let k=z;k<=X;k+=2*j)mem[k>>6]|=1<<((k>>1)&31);
 }
 let prev=3,k=0;for(let p=5;p<=X&&k<D;p+=2)if(!(mem[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-prev)>>1)&1;prev=p;}
 if(k!==D)throw Error("short sieve");
 const W=Math.ceil(R/32), A=new Int32Array(R*W), stamp=new Int32Array(R).fill(-1), u=new Int32Array(W);
 const years=[];let lo=P;
 for(let j=0;j<2*P-1;j++){
  u.fill(0);for(let i=0;i<R;i++)if(b[i*P+j])u[i>>5]|=1<<(i&31);
  let time=j,w=W-1;
  while(w>=0){
   if(u[w]===0){w--;continue;}
   const pivot=(w<<5)+31-Math.clz32(u[w]), line=pivot*W;
   if(stamp[pivot]<0){
    A.set(u,line);stamp[pivot]=time;break;
   }
   if(stamp[pivot]<time){
    for(let l=0;l<=w;l++){const t=A[line+l];A[line+l]=u[l];u[l]^=t;}
    const p=stamp[pivot];stamp[pivot]=time;time=p;
   }else{for(let l=0;l<=w;l++)u[l]^=A[line+l];}
  }
  if(j>=P-1){let r=0;for(const x of stamp)if(x>=j-P+1)r++;years.push(r);lo=Math.min(lo,r);}
 }
 return {P,R,D,lo,prev,phases:years.length,all:years.every(x=>x===P)};
}
for (const [P,R] of [[32,44],[1024,1088],[4096,4160]]) console.log(scan(P,R));
```
