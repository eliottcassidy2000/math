# The odd Rule-90 ancestry carries an exact integer interval fold

The [rooted Rule-90 code](https://github.com/eliottcassidy2000/math/blob/9cb060037fb0683726f980b263eb9815cae8a08d/research/shannon-rule90-rooted-path-bijection-gilbreath-prime-ownership.md) determines the geometric owner of an odd cell from parity alone. It does not determine the cell's height. Along that fixed path we can, however, propagate the **exact set of possible odd heights** in a natural relaxed model, using only two interval endpoints.

If the odd parent has height (2q+1) and the even sibling (2s), the child's half-height above one is
[
 f(q-s),\qquad f(x)=\begin{cases}x,&x\ge 0,\\-x-1,&x<0.\end{cases}
]
Suppose the possible current half-heights form ([l,h]\cap\mathbb Z) and the next sibling half-heights range independently over ([a,b]\cap\mathbb Z). Their differences are every integer in ([l-b,h-a]). The image under the fold is again an integer interval. Its maximum is the larger of the two folded endpoints. Its minimum is zero if the difference interval contains −1 or 0, and otherwise the lesser folded endpoint. This proves the update and, by induction, exactness for a whole independently ranged sibling list. It remains a safe outer bound when sibling values are correlated; exactness in the relaxed model does not make its adverse choices realizable by one prime tape.

As a consequence, (k) known siblings of height 2 in succession reset every odd input at most (2k+1) to 1, with no output ambiguity. In contrast, large even siblings can create a fresh defect even after the odd path has reached 1. The interval fold makes that distinction without using probability or an average owner displacement.

## Row-238 check around the new jump

On half-gap indices 10,654,000–10,657,999, there are 1,858 odd row-238 apices whose full cones are inside the collar. Use the actual even sibling values along each odd ancestry and discard the actual owning half-gap, allowing it to be **any odd height at most 117**, the largest odd input in the 10,680,000-gap reference fixture.

- The sibling list alone forces apex 1 in **402 of 1,858** cases. Restrict the owner to the observed collar maximum 97 and this becomes **499**.
- In the largest remaining relaxed interval, the possibilities are 51 different odd heights. Thus even the entire exact sibling list need not force the correct answer if the owner magnitude is discarded.
- If each sibling is instead allowed to vary independently by ±2 in its original even height (truncated at zero), **none** of these paths can certify apex 1 from the same owner cap. This is an obstruction to that rectangular uncertainty relaxation, not to actual coarse bands; those preserve correlations absent here.

The comparison is a finite isolation of the lost magnitude constraint, not a proposed proof of Gilbreath. The [full row-238 all-powers certificate](https://github.com/eliottcassidy2000/math/blob/c56507660f53643651148e33388d680a14a0d7c1/research/nemenyi-gilbreath-sixteen-million-all-prime-powers-row238-online.md) keeps the whole difference history and is unaffected by the relaxation.

## Replay
```js
function primePowerTape(N=16777216){
 const limit=200000000,S=new Uint8Array((limit>>1)+1),raw=new Uint8Array(N),P=new Int32Array(N+1);
 let j=0,prev=0;
 for(let p=3;p<limit;p+=2)if(!S[p>>1]){
   if(p*p<limit)for(let z=p*p;z<limit;z+=2*p)S[z>>1]=1;
   if(j<=N){P[j]=p;if(j){const g=(p-prev)/2;if(g>255)throw Error('gap overflow');raw[j-1]=g;}prev=p;j++;}
 }
 if(j!==N+1||P[N]>=limit)throw Error("fixture");
 for(let p=3;p*p<limit;p+=2)if(!S[p>>1])for(let z=p*p;z<limit;z*=p)S[z>>1]=2;
 return {N,S,raw,P};
}


const fld=x=>x>=0?x:-x-1;
function advance(lo,hi,a,b){
 const x=lo-b,y=hi-a;
 return [x<=0&&y>=-1?0:Math.min(fld(x),fld(y)),Math.max(fld(x),fld(y))];
}
function collar(F,start,stop,D){
 const {raw,P}=F,N=stop-start,R=[raw.slice(start,stop)];
 const maxOdd=raw.reduce((a,x)=>(x&1)&&x>a?x:a,1);
 for(let d=1;d<=D;d++){const z=R[d-1],y=new Uint8Array(z.length-1);
  for(let j=0;j<y.length;j++)y[j]=Math.abs(z[j]-z[j+1]);
  R.push(y);
 }
 const odd={n:0,resetGlobal:0,resetLocal:0,widthHist:{},peakWidth:0,maxOwner:0,notReset:null,oneSlackReset:0,zeros:0,maxEven:0};
 let localOdd=1;for(let z of R[0])if(z&1)localOdd=Math.max(localOdd,z);
 for(let j=0;j<R[D].length;j++){
  if(!(R[D][j]&1))continue;
  odd.n++;
  const E=[];let i=j;
  for(let r=D;r;r--){
   const a=R[r-1][i],b=R[r-1][i+1];
   if((a&1)===(b&1))throw Error("odd path");
   if(a&1)E.push(b/2);else{E.push(a/2);i++;}
  }
  odd.maxEven=Math.max(odd.maxEven,2*Math.max(...E));
  odd.maxOwner=Math.max(odd.maxOwner,R[0][i]);
  const apply=(lo,hi,eps=0)=>{
   for(let k=E.length-1;k>=0;k--)[lo,hi]=advance(lo,hi,Math.max(0,E[k]-eps),E[k]+eps);
   return [lo,hi];
  };
  const g=apply(0,(maxOdd-1)/2),l=apply(0,(localOdd-1)/2);
  const a=apply((R[0][i]-1)/2,(R[0][i]-1)/2);
  if(a[0]!==a[1]||2*a[0]+1!==R[D][j])throw Error("exact");
  if(!g[1])odd.resetGlobal++;else odd.notReset??=[start+j,start+i,R[0][i],g,E];
  if(!l[1])odd.resetLocal++;
  if(!apply(0,(maxOdd-1)/2,1)[1])odd.oneSlackReset++;
  if(!E.some(Boolean))odd.zeros++;
  const span=g[1]-g[0];odd.widthHist[span]=(odd.widthHist[span]??0)+1;odd.peakWidth=Math.max(odd.peakWidth,span);
 }
 return {start,stop,D,maxOdd,localOdd,odd};
}
const r=collar(primePowerTape(10680000),10654000,10658000,238);
if(r.maxOdd!==117||r.localOdd!==97||r.odd.n!==1858||r.odd.resetGlobal!==402||
 r.odd.resetLocal!==499||r.odd.peakWidth!==50||r.odd.oneSlackReset!==0)throw Error(r);
```
