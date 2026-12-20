# Exact early coalescence tradeoff for fixed four-wide bands

On the 262,144-half-gap prime prefix through 3,681,151, how many raw values can be left ambiguous if the **entire row d** must already be exact? Use the fixed four-wide bands plus parity, i.e. {1,3},{2,4},{5,7},{6,8}, etc. At each site decide between that full two-choice band and the original exact value. Keep the first d+1 raw sites exact so the earlier leading column is protected. The optimal offline answer for the actual reference prefix is:

| Merge depth d | Individually safe ambiguous sites | Maximum simultaneously ambiguous sites |
|---:|---:|---:|
| 1 | 3,185 | 3,182 |
| 2 | 6,630 | 6,346 |
| 3 | 8,165 | 7,615 |
| 4 | 12,580 | 11,366 |
| 5 | 15,804 | 13,958 |
| 6 | 21,716 | **18,548** |

For example, at depth six all singly safe sites cannot coexist; at least 3,168 of them must be read anyway. The optimum certifies the same exact row 110 and has a fully binary row 112. This prices the requirement of an early exact merge, not the weaker seed-cap model, faster online acquisition, or the larger offline banks that need not merge until row 110. It differs from [the custom-palette row-two bank](https://github.com/eliottcassidy2000/math/blob/90e665569204b3c4031bbe82d527da342a5fc9f3/research/nemenyi-gilbreath-row-two-erasure-bank-row110.md) where individual palettes can be tailored, and from [the lifetime-packing early check](https://github.com/eliottcassidy2000/math/blob/a38289b2b8b6d9b9ba8725a25a6b45e72edb2c2d/research/fermat-gilbreath-row110-early-exact-coalescence-by-row16.md) where compatibility is certified without optimizing over arbitrary overlaps.

## Exact recurrence

For every raw window of d+1 sites, classify a subset S as bad if flipping precisely those alternate values changes the depth-d output of that window. A proposed omission mask is legal exactly when it contains no bad subset in any such window. Take the upward closure of each local bad set (computed by subset-edge updates), then scan left to right. Retain which of the last d positions were omitted and the best number of omissions reaching that state. When reading or omitting the next value completes a window, reject if that restriction lies in the upward closure. Future windows never revisit earlier positions; induction proves optimality over all eligible masks. A bad singleton gives an obligatory exact read even for an adaptive policy along this actual input, if its guarantee is row-d equality for all completions of the given independent bands. Joint bad sets impose further constraints. The optimization does not claim its chosen bank can be discovered without seeing the original values.

The six-row witness was separately checked from the lower corner by enumerating 198,211 nonreference local combinations in its cones and folding that representative through 112. No exact value at an omitted site is needed to verify invariance from the supplied coarse record: constancy can be checked against its lower representative. Use all such checks together, not just the singleton list.

```js
function earliestTradeoff(ds=[1,2,3,4,5,6]){
const N=262144,S=new Uint8Array(3900000),P=[];
for(let p=2;P.length<N+2;p++)if(!S[p]){P.push(p);for(let m=p*p;m<S.length;m+=p)S[m]=1;}
const A=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const Z=A.map(x=>x+(((x&3)===0||(x&3)===3)?-2:2));
const results=[];
for(const d of ds){
const w=1<<d,k=w*2, H=k-1, W=new Uint8Array(d+1), B=new Uint8Array(k);
const forced=new Uint8Array(N), stops=new Uint16Array(N), hist=new Uint32Array(d+2);
let cur=new Int32Array(w).fill(-1e8),prev=new Int32Array(w);cur[0]=0;
const parent=new Uint8Array(N*w);
let checks=0;
for(let i=0;i<N;i++){
 if(i>=d){
  let allowed=H;
  for(let m=0;m<k;m++){
   if(m!==0&&(m&allowed)!==m){B[m]=1;continue;}
   for(let j=0;j<=d;j++)W[j]=(m>>(d-j)&1)?Z[i-d+j]:A[i-d+j];
   for(let t=d;t>0;t--)for(let j=0;j<t;j++)W[j]=Math.abs(W[j+1]-W[j]);
   if(!m){B[0]=W[0];continue;}
   checks++; const bad=W[0]!==B[0];B[m]=+bad;
   if(bad&&(m&(m-1))===0){forced[i-Math.log2(m)]=1;allowed^=m;}
  }
  B[0]=0;
  for(let h=1;h<k;h<<=1)for(let m=0;m<k;m++)if(m&h)B[m]|=B[m^h];
 }else B.fill(0);
 // protect first d+1 raw positions, guaranteeing all earlier leading wall cells.
 for(let z=0;z<w;z++)prev[z]=-1e8;
 for(let y=0;y<w;y++)if(cur[y]>=0){
   for(let b=0;b<=+(i>d);b++){
     const t=(y<<1)|b;
     if(B[t])continue;
     const q=t&(w-1),s=cur[y]+b;
     if(s>prev[q]){prev[q]=s;parent[i*w+q]=y;}
   }
 }
 [cur,prev]=[prev,cur];
}
const best=Math.max(...cur);let q=cur.indexOf(best),first=null,last=null,selected=[];
for(let i=N-1;i>=0;i--){if(q&1){selected.push(i);first=i;if(last===null)last=i;}q=parent[i*w+q];}
let eligible=0;for(let i=d+1;i<N;i++)if(!forced[i])eligible++;
results.push({d,best,eligible,first,last,checks,selected});
}
return results;
}
const data=earliestTradeoff();
const expect=[3182,6346,7615,11366,13958,18548];
for(let i=0;i<expect.length;i++)if(data[i].best!==expect[i])throw Error(i);
```

The prime input is a finite reference; alternative completions are not assumed to be consecutive primes. This does not prove Gilbreath's conjecture.
