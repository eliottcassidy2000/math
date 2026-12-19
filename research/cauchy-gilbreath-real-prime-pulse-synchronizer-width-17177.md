# A genuine prime word cools a cap-four moving suffix of width 17,177

The [spaced-pulse synchronizer](./erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) needs H−1 binary moving-boundary ones, with the first at time at least n and each subsequent separation at least n. Scanning actual translated consecutive prime words with start at least 299,903 and endpoint at most 999,983 gives the following exact **maximal widths for that pulse criterion**, not for general integer dynamics. All seven records come from the same start, **312,197**.

| initial cap H | largest certified width | final selected pulse time |
|---:|---:|---:|
| 2 | 51,534 | 51,534 |
| 3 | 25,767 | 51,534 |
| 4 | 17,177 | 51,534 |
| 5 | 12,882 | 51,534 |
| 6 | 10,306 | 51,533 |
| 7 | 8,587 | 51,524 |
| 8 | 7,361 | 51,530 |

At cap four the pulses occur at **17,180, 34,357, and 51,534**, with final prime **999,979**. From the half-gap row of the genuine block starting at 312,197, every leading entry up to row 94 is binary, and the entire row 94 is binary. This supplies all later boundary bits by parity, rather than assuming that seeing many good apices implies future cooling.

## Exact scan and termination

For each possible starting prime, form exact half-gap rows until the first hot leading entry or the first entirely binary row. In the first case the prefix ending just before the hot pulse is still allowed and is tested. In the second, parity computes the remaining apex at time t as the XOR of row entries at submasks of t−1−D, where D is the all-binary depth. For a proposed n, greedily take each earliest eligible pulse; moving any pulse later cannot help select the required remaining pulses. This gives an exact monotone integer search for n.

There are T remaining gaps, so n≤floor(T/(H−1)). After start 312,241 (inclusive), that bound rules out every improvement in the table. The rejected early starts first heat by time 9, so none gives a competing truncated prefix. The algorithm tests those truncated prefixes too; it does not discard them by assumption.

```js

const X=1000000,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)A[j]=1;}
const min=299903,i0=P.indexOf(min),caps=[2,3,4,5,6,7,8];
const out=caps.map(H=>({H,width:0,witness:null,scans:0,rejects:0}));
function collapse(i){
 let v=Uint16Array.from({length:P.length-1-i},(_,j)=>(P[i+j+1]-P[i+j])/2), D=0,head=[];
 for(;;){
   head.push(v[0]); if(v[0]>1)return {v:null,D,head};
   let hot=false;for(let j=0;j<v.length;j++)if(v[j]>1){hot=true;break;}
   if(!hot)return {v,D,head};
   const w=new Uint16Array(v.length-1);
   for(let j=0;j<w.length;j++)w[j]=Math.abs(v[j+1]-v[j]);
   v=w;D++;
 }
}
function pulses(c,T,H,w){
 const {v,D,head}=c;let last=0,out=[];
 for(let u=1;u<H;u++){
  let j=last+w,lim=T-(H-1-u)*w;
  while(j<=lim){
   let a=j-1-D,b=0;
   if(a<0)b=head[j-1];
   else {let s=a;for(;;){b^=v[s];if(s===0)break;s=(s-1)&a;}}
   if(b)break;
   j++;
  }
  if(j>lim)return null;last=j;out.push(j);
 }
 return out;
}
let i=i0, hotMax=0;
for(;i<P.length-1;i++){
 const T=P.length-1-i;const candidates=out.filter(x=>Math.floor(T/(x.H-1))>x.width);if(!candidates.length)break;
 for(const x of candidates)x.scans++;
 const c=collapse(i),tMax=c.v?T:c.D;if(!c.v){hotMax=Math.max(hotMax,c.D);for(const x of candidates)x.rejects++;}
 for(const x of candidates){let l=x.width,r=Math.floor(tMax/(x.H-1))+1;
  while(r-l>1){let m=(l+r)>>1;if(pulses(c,tMax,x.H,m))l=m;else r=m;}
  if(l>x.width){const v=pulses(c,T,x.H,l);x.width=l;x.witness=[P[i],P[i+v.at(-1)],c.D,v];}
 }
}

const want=[51534,25767,17177,12882,10306,8587,7361];
if(String(out.map(y=>y.width))!==String(want)||P[i]!==312241||hotMax!==8)
 throw Error(JSON.stringify({out,from:P[i],hotMax}));
console.log(out);

```

These are real consecutive-prime continuation words for a hypothetical entering moving suffix of the stated width and cap. In particular this does **not** show that the complete entering prime-2 edge at 312,197 satisfies that width/cap, and does not by itself certify the earlier apices of an arbitrary incoming tape.
