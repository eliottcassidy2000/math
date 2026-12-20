# Every adjacent balanced edit dies by row 238 on the sixteen-million tape

**FINITE-EXACT.** At the new [actual sharp depth 238](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), none of the **6,042,639** compatible single adjacent balanced edits on the 16,777,216-half-gap tape changes any row-238 entry. None is a witness forcing a new divisor test at that depth, even before applying the old tests. This is a full census of adjacent edits, not a coarse proof for arbitrary linked or multiple edits.

This reuses the exact footprint method from the [8m adjacent-edit lower bound](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md). Let g_i be the actual half-gap. The other value in its band is g_i+h_i, with h_i=0 for g_i<3 and otherwise h_i=±2 determined by the position within the band. Change adjacent gaps i,i+1 only when h_i=-h_(i+1)≠0. This preserves the endpoint and changes just the intermediate candidate prime by 2h_i. Starting from those two entries, at each absolute-difference row expand at most one position to the left, compare against the unchanged row, and discard equal exterior entries. An empty difference interval stays empty forever. Thus the method discovers **first full coalescence**, not just whether a new row stays binary.

| Depth | Adjacent edits still differing somewhere |
|---:|---:|
| 80 | 57,112 |
| 110 | 8,425 |
| 129 | 2,514 |
| 160 | 271 |
| 174 | 53 |
| 192 | 12 |
| 200 | 7 |
| 223 | 2 |
| 237 | 2 |
| 238 | 0 |

Exactly two edits are still distinguishable at row 237. Both lie next to the same shock:
- First gap 10,655,463: signed edit −2, moved midpoint 191,913,057 with prime factors {3,7,48,353}.
- First gap 10,655,467: signed edit −2, moved midpoint 191,913,097 with prime factors {29,6,617,693}. This is [Cauchy’s earlier-height witness](https://github.com/eliottcassidy2000/math/blob/3e9d64d770e6ed335aa7499d37e469765822b26d/research/cauchy-gilbreath-row238-shock-height-ambiguity-prime29.md). The old panel rejects the first midpoint but allows the second. Both disagree at row-237 start 10,655,260 and agree at every cell of row 238.

So the next lower-bound search at this depth must go beyond single adjacent swaps, and local differences that oblige prime 29 for earlier maximum heights do not oblige it for row-238 binarity.

## Replay

```js
const emit=console.log;
function scan(){
const N=16777216,END=310248343,D=238,K=32768;
const S=new Uint8Array((END>>4)+1),G=new Uint8Array(N);
for(let p=3;p*p<=END;p+=2)if(!(S[p>>4]&(1<<((p>>1)&7))))for(let q=p*p;q<=END;q+=2*p)S[q>>4]|=1<<((q>>1)&7);
let n=0,p=3;for(let q=5;q<=END;q+=2)if(!(S[q>>4]&(1<<((q>>1)&7)))){const x=(q-p)/2;if(x>255)throw Error(x);G[n++]=x;p=q;}
if(n!==N||p!==END)throw Error([n,p]);
const sign=x=>x<3?0:(x-3&2)?-2:2;
function fac(x){const out=[];for(let d=3;d*d<=x;d+=2)if(x%d===0){out.push(d);while(x%d===0)x/=d;}if(x>1)out.push(x);return out;}
const Q=[3,5,7,11,13,61,809,5897],v=new Uint8Array(D+5),w=v.slice(),out=[],H=new Uint32Array(D+2);
function block(a,b,p,output,hist){const start=Math.max(0,a-D),end=Math.min(N,b+D+2),R=[G.slice(start,end)];
 for(let r=1;r<=D;r++){const u=R[r-1],z=new Uint8Array(u.length-1);for(let j=0;j<z.length;j++)z[j]=Math.abs(u[j]-u[j+1]);R.push(z);}
 let m=0;
 for(let i=a;i<b;i++){
  p+=2*G[i];
  const h=sign(G[i]);if(!h||sign(G[i+1])!==-h)continue;
  m++;let L=i,U=i+1;
  v[0]=G[i]+h;v[1]=G[i+1]-h;
  for(let r=1;r<=D;r++){
   const l=Math.max(0,L-1),u=Math.min(U,N-r-1),A=R[r-1],B=R[r];let j0=u+1,j1=l-1;
   for(let j=l;j<=u;j++){
    const x=j>=L?v[j-L]:A[j-start],y=j+1<=U?v[j+1-L]:A[j+1-start];
    const t=Math.abs(x-y);w[j-l]=t;
    if(t!==B[j-start]){if(j0>u)j0=j;j1=j;}
   }
   if(j1<j0){hist[r]++;break;}
   v.set(w.subarray(j0-l,j1-l+1),0);L=j0;U=j1;
   if(r===D){hist[D+1]++;const q=p+2*h,F=fac(q);
    if(F.length===1&&F[0]===q)throw Error("shifted midpoint should not be prime");
    output.push({i,h,q,F,lo:L,hi:U,height:v[0],Q:F.filter(x=>Q.includes(x))});
   }
  }
 }
 return [p,m];
}
let a0=10655000,b0=10656000,p0=3,close=[];
for(let i=0;i<a0;i++)p0+=2*G[i];
const collar=block(a0,b0,p0,close,new Uint32Array(D+2));emit({close,collar});
let pref=3,attempts=0;
for(let a=0;a<N-1;a+=K){
 const b=Math.min(a+K,N-1),[p,m]=block(a,b,pref,out,H);pref=p;attempts+=m;
 if(a%2097152===0)emit({done:b,attempts,found:out.length});
}
if(pref+2*G[N-1]!==END)throw Error("index");
return {N,END,D,attempts,out,unhit:out.filter(x=>!x.Q.length),hist:[...H]};
}
const z=scan();
if(z.attempts!==6042639||z.out.length||z.hist[238]!==2||
 z.hist.slice(213,238).some(Boolean))throw Error('census');
console.log(z.attempts,z.hist[238]);
```
Use the rank-10,655,000 collar at depth 237 (replace D by 237 in the same replay) to read off the two named differences. The census uses the actual consecutive-prime fixture as required for this obstruction test; it neither supplies those raw data to a prospective coarse observer nor proves the actual depth independently of Weil’s replay.
