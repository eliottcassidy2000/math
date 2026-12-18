# Five signs suffice on the finite cubic-moment width-seven prime corpus

Take every eight-consecutive-odd-prime window ending below 100 million. Report its first and last half-gap, total half-span, and the first three exact power sums of the four free cumulative half-offsets. Then ask a fixed bank of distinct comparison signs, counting zeros as a third answer. Number the 21 signs by rows of lengths 6,5,4,3,2,1, left to right within each row.

| Fault model | Sharp number of signs | Number of optimal banks | Example |
|---|---:|---:|---|
| None | 5 | 12 | 2,3,5,12,15 |
| One flagged erasure | 9 | 28 | 2,3,5,8,10,11,12,15,20 |
| One unflagged wrong sign | 13 | 6 | 2,3,4,5,8,10,11,12,15,16,17,18,21 |

The task is to determine the apex, not the entire window. All 13-sign solutions retain cells 2,3,4,5,8,12,16, each forced by at least one pair whose entire tapes differ at exactly three cells. This is a finite-corpus result, not an actual-prime law beyond the cut or a theorem for integer templates. The full tape itself fails on the latter. The exact prime-window baseline is [here](https://github.com/eliottcassidy2000/math/blob/e72bb13d769e85f38dbca46ef75299b9a4b615d2/research/hardy-gilbreath-width-seven-actual-prime-cubic-moment-scan.md); the fault criterion is the ternary-coordinate version of the distance criterion in the [pair-XOR bank](https://github.com/eliottcassidy2000/math/blob/fdc0f6696726814f986359c6f879f1f026fc9833/research/ramanujan-gilbreath-pair-xor-one-lie-sharp-graph-budget.md), not a pair-XOR query.

## Certificate

From pairs with the same initial reports and different apices, the sieve finds 1,104 distinct sets D of differing comparison cells. A bank B is valid exactly when |B∩D|≥t for every D, with t=1,2,3 respectively. For an erasure, erase the sole distinguishing report if there is one. For a wrong sign, radius-one ternary Hamming balls intersect iff their centers are at distance at most two. Thus these sharp bounds are finite hitting-set counts, not merely reconstructed apex predictions for individual examples.

For every D and each deletion of t−1 elements from D, mark the complement of the surviving set as bad. Downward closure marks precisely the banks that can miss too many differences. The replay checks all 2^21 banks by that closure. Hashing in the corpus sieve only indexes candidates; exact moment keys are compared before adding masks.

```js

function run(N){
  const s=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!s[p>>1])for(let i=p*p;i<=N;i+=2*p)s[i>>1]=1;
  const P=new Int32Array(Math.ceil(1.3*N/Math.log(N)));let n=0;
  for(let p=3;p<=N;p+=2)if(!s[p>>1])P[n++]=p;
  if(n>P.length)throw Error("capacity");
  const bank=new Int32Array(1<<Math.ceil(Math.log2(n*1.5)));
  const next=new Int32Array(n),hashes=new Uint32Array(n);
  function row(i){return Array.from({length:8},(_,k)=>(P[i+k]-P[i])/2);}
  function stats(x){let a=0,b=0,c=0;for(let i=2;i<=5;i++){a+=x[i];b+=x[i]**2;c+=x[i]**3;}return [x[1],x[6],x[7],a,b,c];}
  function obs(x){let y=x.slice(1).map((z,i)=>z-x[i]),t=0;while(y.length>1)y=y.slice(1).map((z,i)=>{let d=z-y[i];t=t*3+1+Math.sign(d);return Math.abs(d);});return [t,y[0]];}
  let out=[], collisions=0, exact=0, distinct=0, dd={},closest=[], masks=new Map();
  for(let i=0;i+7<n;i++){
    const x=row(i);if(x[7]>10000)throw Error('half-span bound');const a=stats(x);let h=2166136261;
    for(const z of a)h=Math.imul(h^z,16777619);h=(h^h>>>16)>>>0;
    const k=h&(bank.length-1);
    for(let j0=bank[k];j0;j0=next[j0-1]){const j=j0-1;if(hashes[j]!==h)continue;collisions++;
      const y=row(j),b=stats(y);if(!a.every((z,k)=>z===b[k]))continue;
      exact++;if(x.every((z,k)=>z===y[k]))continue;distinct++;
      const X=obs(x),Y=obs(y);if(X[1]!==Y[1]){let a=X[0],b=Y[0],d=0,mask=0,k=0;while(a||b){if((a%3)!==(b%3)){d++;mask|=1<<(20-k);}k++;a=Math.floor(a/3);b=Math.floor(b/3);}if(!masks.has(mask))masks.set(mask,[P[i],P[j],X[1],Y[1]]);dd[d]=(dd[d]||0)+1;if(!d)out.push([P[i],P[j],x,y,X,Y]);if(!closest.length||d<closest[0])closest=[d,P[i],P[j],x,y,X,Y];}
    }
    hashes[i]=h;next[i]=bank[k];bank[k]=i+1;
  }
  return {N,n,collisions,exact,distinct,dd,closest,out,masks:[...masks]};
}

function bank(masks, target){
const N=1<<21,U=N-1, bad=new Uint8Array(N),freq=new Uint8Array(N);
for(let i=1;i<N;i++)freq[i]=freq[i>>1]+(i&1);
function drop(d,rest,left){
 if(!left){bad[U^d]=1;return;}
 for(;rest;rest&=rest-1){const bit=rest&-rest;drop(d^bit,rest^bit,left-1);}
}
let forced=0;
for(let [d] of masks){
 if(freq[d]<target){bad[U]=1;break;}
 if(freq[d]===target)forced|=d;
 drop(d,d,target-1);
}
for(let bit=1;bit<N;bit*=2)for(let i=0;i<N;i+=2*bit)
for(let j=i;j<i+bit;j++)bad[j]|=bad[j|bit];
let min=22, opts=[],cnt=0;
for(let i=0;i<N;i++)if(!bad[i]&&freq[i]<=min){
  if(freq[i]<min){min=freq[i];opts=[];cnt=0;}
  cnt++;if(opts.length<30)opts.push(Array.from({length:21},(_,k)=>k+1).filter(k=>i&(1<<(k-1))));
}
return {target,min,cnt,opts,forced:Array.from({length:21},(_,k)=>k+1).filter(k=>forced&(1<<(k-1)))};
}

const M=run(100000000).masks;
if(M.length!==1104)throw Error('mask count');
const result=[1,2,3].map(t=>bank(M,t));
if(JSON.stringify(result.map(r=>[r.min,r.cnt]))!=="[[5,12],[9,28],[13,6]]")throw Error(JSON.stringify(result));
console.log(result);
```
