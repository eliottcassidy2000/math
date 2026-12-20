# Every single balanced adjacent swap in the new half preserves binary row 238

On the [16,777,216-gap fixture with actual sharp row 238](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), take an otherwise actual tape and change two adjacent half-gaps by (+2,−2) or (−2,+2), keeping both within their observed bands. Require the changed intermediate position to pass the original eight-prime panel. With both changed gaps in the second half, **all 803,002 such single swaps keep row 238 binary**. This covers all the new half's individual same-span adjacent witnesses in this model; it does not cover linked or simultaneous edits, or a swap crossing the midpoint.

## Sparse diagonal replay

Each swap changes only one intermediate position; all later positions coincide. The code streams the true right-ending diagonal to depth 64, with two preceding diagonals. A modified diagonal is kept only between its first and last changes, and updated using exact absolute differences. If its depth-64 entry ever differs from the baseline, mark that swap for the full row-238 replay. There are **23,935** such marked swaps. A swap that never differs at row 64 cannot differ at row 238, because all later rows use only row 64. Right endpoints not yet reached at the finite cutoff do not enter the claim. The full triangular replay on the local collar of every marked swap checks all row-238 cells whose inputs could meet either changed gap. None is nonbinary. This proof uses exact actual half-gaps as the baseline for testing a one-swap family, not as an input to any claimed coarse-only certificate.

```js
function run() {
const N=16777216,begin=8388608,limit=350000000,S=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<limit;p+=2)if(!S[p>>1])for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;
const Q=[3,5,7,11,13,61,809,5897],per=915915,M=new Uint8Array(per).fill(1);
for(const q of Q.slice(0,6))for(let i=0;i<per;i+=q)M[i]=0;
const ok=p=>M[p%per]&&p%809&&p%5897;
const R=64,tape=new Uint8Array(N),hiRisk=[];
let B=new Uint8Array(R+1),Bprev=B.slice(),Btwo=B.slice(),live=[],steps=0,scanned=0,peak=0,prime=3,j=0;
function alternate(x){if(x<3)return x;const a=3+4*Math.floor((x-3)/4)+((x-3)&1);return x===a?a+2:a}
function up(A,P,V,low,high,input){
 let L=input===A[0]?R+1:0,H=L===0?0:-1,w=[],a=input;
 if(L===0)w[0]=input;
 let r=1;
 if(L!==0&&low>0){r=low+1;if(r>R)return null;a=A[r-1];}
 for(;r<=R;r++){
  const b=r-1>=low&&r-1<=high?V[r-1-low]:P[r-1];a=Math.abs(a-b);
  if(a!==A[r]){L=Math.min(L,r);H=r;w[r]=a;}
  if(r>high&&a===A[r])break;
 }
 if(H<0)return null;
 const values=new Uint8Array(H-L+1);for(let i=L;i<=H;i++)values[i-L]=w[i]??A[i];
 return {L,H,values};
}
for(let p=5;j<N&&p<limit;p+=2)if(!S[p>>1]){
 let x=(p-prime)/2;tape[j]=x;
 if(j>=begin-R-2){
  B[0]=x;for(let r=1;r<=R;r++)B[r]=Math.abs(Bprev[r-1]-B[r-1]);
  if(j>=begin+1){
   const next=[];
   for(const t of live){
    const u=up(B,Bprev,t.values,t.L,t.H,x);
    if(u){if(u.H===R)hiRisk.push([t.i,t.delta,t.mid,j]);else next.push({...u,i:t.i,delta:t.delta,mid:t.mid});}
   }
   const x0=tape[j-1],y0=alternate(x0),delta=y0-x0,y=x-delta,mid=prime+2*delta;
   if(delta&&alternate(x)===y&&ok(mid)){
    scanned++;
    const u=up(Bprev,Btwo,[],R+1,-1,y0);
    const v=up(B,Bprev,u?.values??[],u?.L??R+1,u?.H??-1,y);
    if(v){if(v.H===R)hiRisk.push([j-1,delta,mid,j]);else next.push({...v,i:j-1,delta,mid});}
    // If the first altered right edge is nonzero at R, record even if the next edge cools.
    if(u?.H===R)hiRisk.push([j-1,delta,mid,j-1]);
   }
   live=next;peak=Math.max(peak,live.length);
  }
  [B,Bprev,Btwo]=[Btwo,B,Bprev];
 }
 prime=p;j++;
}
if(j!==N)throw Error(j);
const uniq=[...new Map(hiRisk.map(v=>[v[0],v])).values()];
function upperCheck(i,delta){
 const a=Math.max(0,i-238),b=Math.min(N,i+240),r=tape.slice(a,b);
 r[i-a]+=delta;r[i-a+1]-=delta;
 let n=r.length;for(let j=0;j<238;j++){for(let k=0;k<n-1;k++)r[k]=Math.abs(r[k+1]-r[k]);n--;}
 const bad=[];for(let j=0;j<n;j++)if(r[j]>1)bad.push([a+j,r[j]]);return bad;
}
const hits=[];for(const [i,delta,mid,hit] of uniq){const bad=upperCheck(i,delta);if(bad.length)hits.push({i,delta,mid,hit,bad});}
return {scanned,peak,hiRisk:uniq.length,hits,prime,still:live.length};
}
const z=run();if(z.scanned!==803002||z.hiRisk!==23935||z.hits.length||z.prime!==310248343)throw Error(JSON.stringify(z));
```
