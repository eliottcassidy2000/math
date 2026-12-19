# Eight disjoint read obstructions for the Gilbreath metric skip

The [16-gap certificate](https://github.com/eliottcassidy2000/math/blob/52b8a0d486948cef7093ec357e4f9da982913a54/research/gilbreath-metric-skip-sixteen-gap-only-incremental-certificate.md) is inclusion-minimal, but this need not hold against different read positions. Here is a bank-independent lower bound for the **same interval-upper-bound observer**. In the measured 8,192-gap panel, with common cap 36 and all mod-eight colors supplied, certify the wall using gap reads only. Then at least **eight** gap positions must be read, one from each of these disjoint inclusive intervals (zero-based indices):

| Interval | First failed wall depth if all its gaps are unread |
|---|---:|
| 0 | 1 |
| 1 | 1 |
| 2 | 2 |
| 7–8 | 8 |
| 9–10 | 12 |
| 13–14 | 24 |
| 21–22 | 38 |
| 32–38 | 61 |

For each obstruction, give the observer every exact gap **outside** that interval. Leave the gaps inside at the common cap rounded down to their mod-eight colors. Replaying the exact same oriented one-row and metric two-row upper caps produces the displayed wall failure. Any other bank skipping that interval has weakly larger input caps, so monotonicity forces failure there too. The eight intervals are disjoint; the lower bound follows. The failure is of the observer, not a claim that the unknown gaps admit a false wall in a stronger correlated model. The current gap-only optimum for this observer is therefore in [8,16].

For a mixed-budget upper bound, replace reads 0, 1, 2 in the 16-gap bank by the prime anchor 11. Given prime 3, the three half-gaps sum to 4. Their positive mod-eight representatives are 1,1,2 and already sum to 4, so the anchor determines the same three exact caps. This yields 14 source reads (one anchor and 13 gaps) for the metric observer. The disjoint gap-only lower bound does not constrain that mixed model.

## Exact replay

Initialize with every gap read, then undo each whole interval independently and restore it before testing the next. This uses the verified incremental recurrence, not the withdrawn exact-equality contraction.
```js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const M of [8]){
 const mask=M-1, A=new Int16Array(K).fill(30000);
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1]; A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));let prev=30000;
 for(let i=0;i<r.length;i++){
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,b=A[i];
 A[i]=Math.min(prev,((aa-bb)&mask)===c?b+(c+bb-aa)/M:30000);
 prev=((bb-aa)&mask)===c?b+(c+aa-bb)/M:30000;
 } A[r.length]=prev;
 }
 const need=[],fail=[];for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail.push(i);
 if(Math.floor((H-(a[i]&mask))/M)>A[i])need.push(i);
 }
 stats.push({need,A});
}

const {need,A}=stats[0], read=new Uint8Array(K);
const peel=need.slice().sort((i,j)=>(Math.floor(a[i]/8)-A[i])-(Math.floor(a[j]/8)-A[j])||i-j);

function at(t,i,U){
 const a=rows[t-1][i],b=rows[t-1][i+1],c=rows[t][i],P=U[t-1];
 let w=Math.max(((a-b)&7)===c?P[i]-b-(t===1&&!b?8:0):-1000,((b-a)&7)===c?P[i+1]-a-(t===1&&!a?8:0):-1000);
 if(t>1){
  const g=rows[t-2],Q=U[t-2],x=g[i],y=g[i+2];
  const z=Math.max(Q[i]-y-(t===2&&!y?8:0), Q[i+2]-x-(t===2&&!x?8:0));
  w=Math.min(w,z-((z-c)&7));
 }
 return w;
}
const bank=[0,1,2,7,9,14,19,22,38,51,82,101,230,460,572,1286], base=new Set(Array.from({length:K},(_,i)=>i)), blank=i=>H-((H-rows[0][i])&7);
const U=rows.map(r=>new Uint8Array(r.length));
for(let i=0;i<K;i++)U[0][i]=base.has(i)?a[i]:blank(i);
let initReset=0;
for(let t=1;t<K;t++){
 let cap=0;
 for(let i=0;i<K-t;i++){let z=at(t,i,U);if(z<rows[t][i])throw ["invalid",t,i,z];U[t][i]=z;cap=Math.max(cap,z);}
 if(U[t][0]>1)throw ["baseline fails",t];
 if(!initReset&&cap<=1)initReset=t;
 if(initReset){for(let k=t+1;k<K;k++)U[k].set(rows[k]);break;}
}
function attempt(j,end=j){
 let lo=j,hi=end, l2=K,h2=-1, failure=0, changes=0;
 const logs=[];for(let v=j;v<=end;v++){logs.push([0,v,U[0][v]]);U[0][v]=blank(v);}
 for(let t=1;t<K;t++){
  const x=Math.max(0,Math.min(lo-1,l2-2)),y=Math.min(K-t-1,Math.max(hi,h2));
  let m=K,n=-1;
  for(let i=x;i<=y;i++){
    const old=U[t][i],next=at(t,i,U);
    if(next<old)throw ["decrease",j,t,i];
    if(next===old)continue;
    if(i===0&&next>1){failure=t;break;}
    logs.push([t,i,old]);U[t][i]=next;m=Math.min(m,i);n=i;changes++;
  }
  if(failure)break;
  if(n<0&&hi<0)break;
  l2=lo;h2=hi;lo=m;hi=n;
 }
 for(let k=logs.length-1;k>=0;k--){const [t,i,v]=logs[k];U[t][i]=v;}
 return {failure,changes};
}

const witness=[[0,0,1],[1,1,1],[2,2,2],[7,8,8],[9,10,12],[13,14,24],[21,22,38],[32,38,61]];
for(const [l,r,t] of witness)if(attempt(l,r).failure!==t)throw [l,r,t];
console.log(witness);```
