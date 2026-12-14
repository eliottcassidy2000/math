# Plateau entrance windows: raw origins through height 21

Extend the [marked-divisor deadline envelope](https://github.com/eliottcassidy2000/math/blob/98e0924f08198ffe891d22a460dc2f0844e256c0/research/gilbreath_marked_divisor_plateau_deadline_envelope_20261214.md) by retaining possible entry times rather than allowing every time up to the deadline.

**Finite certificate.** On the first 262,144 odd-prime half-gaps (ending at prime 3,681,151), no raw source of height at most 21 feeds any orange wall cell. This covers every arrival height from such a source and tests only 98 shallow entry rows. It places no condition on higher origins or on omitted later primes.

If a route enters height h in row t, its zero-toll interval in that row lies within a maximal h-divisible run [a,b] and contains a marked entry equal to h. A positive next toll v must use a neighbor immediately outside that run, with residue +/-v mod h, by the signed one-endpoint inverse. If the leftmost and rightmost h marks are f,l, the next entrance row lies in [t+f-a+1,t+b-a+1] for a left exit, or [t+b-l+1,t+b-a+1] for a right exit. Indeed the support interval touches the exit side and contains at least one of the marks. Keep the union of those intervals. The filter is necessary, not a claim of exact route gluing. Compare Euler's [position lift](https://github.com/eliottcassidy2000/abstract-structures/blob/39b41733c194aaba5695a1a4cbdcd3fcd44a5a66/cards/marked-ray-escape/gilbreath-divisor-plateau-position-lift.md), which also tracks the destination column.

The first payment uses actual adjacent raw gaps. After the final payment, a wall arrival requires a marked h-divisible initial run in its entrance row. Thus no such initial runs among all eligible entries, and no overflow beyond the tested shallow rows, certify all supported wall targets. The degree-zero wall value is 1. For cap 21 the exact-window sweep keeps 977 (height,row) pairs, versus 978 in the older envelope. Both have the same final row and pass the certificate; extending the origin cap in this replay is not due to the single dropped state.

```js
const N=2**18,M=4000000,K=22,C=256, b=new Uint8Array(M);
for(let p=3;p*p<M;p+=2)if(!b[p])for(let j=p*p;j<M;j+=2*p)b[j]=1;
let p=3,z=0;const x=new Int32Array(N);
for(let i=5;i<M&&z<N;i+=2)if(!b[i]){x[z++]=(i-p)/2;p=i}
if(z!==N||p!==3681151||x[0]!==1)throw Error("prime tape");
const T=Array.from({length:K},()=>new Uint8Array(C+2)),U=new Int32Array(K);
for(let i=0;i+1<N;i++){
 const h=Math.abs(x[i]-x[i+1]);
 if(h>=2&&Math.max(x[i],x[i+1])<K){T[h][1]=1;U[h]=1}
}
let aCount=0,bCount=0,last=0,hit=0;
for(let t=1;t<=C;t++){
 const n=N-t;
 for(let j=0;j<n;j++)x[j]=Math.abs(x[j]-x[j+1]);
 let active=false;
 for(let h=2;h<K;h++){
  const A=T[h][t],B=U[h]>=t;
  if(!A&&!B)continue;
  active=true;if(A){aCount++;last=t}if(B)bCount++;
  let s=0,f=-1,l=-1;
  for(let j=0;j<=n;j++){
   if(j<n&&x[j]%h===0){if(x[j]===h){if(f<0)f=j;l=j}continue}
   if(f>=0){
    if(!s&&(A||B))hit++;
    const end=Math.min(C+1,t+j-s);
    const exit=(i,start)=>{
     if(i<0||i>=n)return;const r=x[i]%h;
     for(const v of [r,h-r])if(v>0&&h-v>=2){
      if(A&&start<=end)T[h-v].fill(1,start,end+1);
      if(B)U[h-v]=Math.max(U[h-v],end);
     }
    };
    exit(s-1,t+f-s+1);exit(j,t+j-l);
   }
   s=j+1;f=l=-1;
  }
 }
 if(!active)break;
}
if(aCount!==977||bCount!==978||last!==98||hit||T.some(y=>y[C+1])||U.includes(C+1))
 throw Error([aCount,bCount,last,hit]);
```

Independent weaker check: on the first 1,048,576 half-gaps, using only top residue classes and unmarked divisible-run lengths, the last-positive-payment bounds for raw heights 5 through 9 are 29,32,43,75,95. The anchor wall values at depths 30,34,43,79,98 are 1, with all earlier depths binary. These anchors forbid a higher-than-one zero-toll suffix from any of those origins on that finite prefix.
