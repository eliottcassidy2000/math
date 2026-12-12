# Exact minimum-weight inverse Pascal certificates for Gilbreath runways

This tightens [Nemenyi's binary lane bounds](https://github.com/eliottcassidy2000/math/commit/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55) using the minimum-cost version of [the paired Pascal likelihood recursion](https://github.com/eliottcassidy2000/math/commit/bfdc3f5cf43939cfaee7c29a1e166d0c7a819666). The 100,000-prime prefix certifies **1,782** arbitrary further even gaps up to 114, an increase of five over the relaxed lane bound. The 10,000-prime prefix certifies **281**, an increase of six. This is finite robustness, not a proof for unbounded prime prefixes.

## Optimize the full constraint, not just compatible lane complements

Given a word \(y\) of length \(n-t\), let \(B\) range over all \(n\)-bit words with \(D^tB=y\), \(D=I+S\). Assign arbitrary costs \(c_i(0),c_i(1)\) and minimize their sum. The special choice \(c_i(0)=0,c_i(1)=1\) gives exact minimum suffix weight. Take the greatest dyadic \(P<n\), \(d=n-P\), and use paired XORs \(e_i=B_i\oplus B_{P+i}\), \(0\le i<d\).

* If \(t\ge P\), the required equation is \(D^{t-P}e=y\). Minimize each of the two-bit costs separately at each possible XOR, obtaining \(c'_i(e)=\min_b(c_i(b)+c_{P+i}(b\oplus e))\). Add the unconstrained minima for \(d\le i<P\), then recurse on \(e\).
* If \(t<P\), the seam \(e=D^{P-t}y\) is known. Fold the cost of the second endpoint into the first: \(c'_i(b)=c_i(b)+c_{P+i}(b\oplus e_i)\), for \(i<d\); costs at \(d\le i<P\) stay unchanged. Recurse on the first \(P\) registers with output \(y_{[0,P-t)}\).

The seam and that output prefix reconstruct \(y\) by the monic triangular recurrence. Thus the recursion optimizes over exactly the permitted fiber, not a superset. The bases are a pinned word at \(t=0\) and independent choices at \(t=n\). It runs in \(O(n\log n)\) arithmetic operations, since the sum of visited lengths is \(O(n)\) and each seam can be formed by its dyadic shifts. Saving minimizing endpoint choices also recovers a witness. The weighted version can include fixed observed bits by making the incompatible bit cost infinite.

The two branches are the min-plus analogues of marginalizing an unknown pair and conditioning on an observed XOR. The ordinary lane bound retains only one longer difference constraint; it is safe but can miss a large part of the binary margin.

## Apply to the actual finite runway

Keep Nemenyi's same binary drive and same greedy integer drain for each \(j\): stop after \(K-1\) disjoint width-\(j\) blocks begun at a drive 1, where \(K\) is the normalized gap cap. At that cutoff the binary suffix \(B\) of the new right edge satisfies \(D^jB=A\) for the remaining old drive \(A\). Compute the exact minimum weight as above. If it reaches \(K-1\), reverse folds starting with \([0,1]\) pay every earlier reading (which is at most \(K\)) and certify one more arbitrary append.

| Prime prefix | Max ordinary gap | Previous certificate | Exact Pascal certificate | Minimum at first unpassed \(j\) |
|---:|---:|---:|---:|---:|
| 1,000 | 34 | 58 | 58 | 11 |
| 10,000 | 72 | 275 | 281 | 31 |
| 100,000 | 114 | 1,777 | 1,782 | 21 |

At \(j=1777\), the old lane bound was 36 against 56 required; the true binary minimum is 134. At \(j=1781\), the last certified additional stage, it is 58. The binary optimum at the first unpassed stage need not be an *integer-reachable* continuation from the bounded appends. Thus these are exact optima of the suffix relaxation, not upper bounds on the true runway. The fact that the remaining old drive is short at cutoff suggests improving the integer drain, not further optimizing its binary suffix.

## Archive cues

- [Tropical tournament polynomial](https://github.com/eliottcassidy2000/math/commit/e655fb8612b896acf7a333bf1c63ceefe7d15697): switch from a counting calculation to minimum plus addition on the same structural decomposition.
- [Depth–width obstruction](https://github.com/eliottcassidy2000/math/commit/e1add4cd7a9fda6f854e340c7e58fb2af3ef357e): keep track of which formal footprints are realized; here the longer-step lane relaxation admits unattainable binary footprints.
- [The elementary Turán/discriminant argument](https://github.com/eliottcassidy2000/math/commit/ef3dceba78e62e82f3705663b4032536eb57b922): isolate a decisive inequality before analyzing a larger object; here the verified suffix minimum alone pays the fold budget.

Exact replay checks 4,082 weighted binary fibers by exhaustive enumeration and the three displayed runways using the earlier verified lane intervals followed by exact optimization.

```js
function primeEdge(N){
 const flag=new Uint8Array(1500000),p=[];
 for(let i=2;i<flag.length&&p.length<N;i++)if(!flag[i]){
  p.push(i);if(i*i<flag.length)for(let j=i*i;j<flag.length;j+=i)flag[j]=1;
 }
 const a=Int32Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2),K=Math.max(...a),l=a.length;
 let n=l,pre=[],d=0;
 for(;;){
  if(a[0]>1)throw Error('existing left edge');
  let m=0;for(let j=0;j<n;j++)m=Math.max(m,a[j]);
  if(m<=1)break;
  pre.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);n--;d++;
 }
 const bin=Uint8Array.from({length:n},(_,i)=>a[n-1-i]);
 for(let b=1;b<n;b*=2)for(let i=0;i<n;i++)if(i&b)bin[i]^=bin[i-b];
 return {N,end:p.at(-1),K,bin,depth:d,pre};
}

function D(x,t){x=x.slice();for(let d=1;t;d*=2,t>>=1)if(t&1){for(let i=0;i+d<x.length;i++)x[i]^=x[i+d];x=x.subarray(0,x.length-d);}return x;}
function opt(U,V,t,y){
 let n=U.length,base=0;
 for(;;){
  if(t===0){for(let i=0;i<n;i++)base+=y[i]?V[i]:U[i];return base;}
  if(t===n){for(let i=0;i<n;i++)base+=Math.min(U[i],V[i]);return base;}
  const P=2**Math.floor(Math.log2(n-1)),c=n-P;
  if(t>=P){
   for(let i=0;i<c;i++){
    const a=U[i],b=V[i],x=U[i+P],z=V[i+P];
    U[i]=Math.min(a+x,b+z);V[i]=Math.min(a+z,b+x);
   }
   for(let i=c;i<P;i++)base+=Math.min(U[i],V[i]);
   n=c;t-=P;
  }else{
   const e=D(y,P-t);
   for(let i=0;i<c;i++){U[i]+=e[i]?V[i+P]:U[i+P];V[i]+=e[i]?U[i+P]:V[i+P];}
   n=P;y=y.subarray(0,P-t);
  }
 }
}
let tests=0;
for(let n=1;n<=10;n++)for(let t=0;t<=n;t++){
 const U=Int32Array.from({length:n},(_,i)=>(7*i+5*t)%13-6);
 const V=Int32Array.from({length:n},(_,i)=>(11*i+3*t+1)%17-8);
 const W=new Array(2**(n-t)).fill(Infinity);
 const bits=(a,n)=>Uint8Array.from({length:n},(_,i)=>(a>>i)&1);
 for(let m=0;m<2**n;m++){
  const x=bits(m,n),y=D(x,t),k=y.reduce((s,b,i)=>s+(b<<i),0);
  const val=x.reduce((s,b,i)=>s+(b?V[i]:U[i]),0);
  W[k]=Math.min(W[k],val);
 }
 for(let i=0;i<W.length;i++){if(opt(U.slice(),V.slice(),t,bits(i,n-t))!==W[i])throw Error([n,t,i]);tests++;}
}
function improved(N,start){
 const {bin:a,K}=primeEdge(N),n=a.length,next=new Int32Array(n+1);next[n]=n;
 for(let i=n-1;i>=0;i--)next[i]=a[i]?i:next[i+1];
 let out=[];
 for(let j=start;j<start+200;j++){
  let b=0;for(let l=0;l<K-1;l++){if(b>=n){b=n+j;break;}b=next[b]+j;}
  if(b>=n){out.push([j,n-b,null]);break;}
  const m=n-b+j,f=opt(new Int32Array(m),new Int32Array(m).fill(1),j,a.subarray(b));
  out.push([j,n-b,f]);if(f<K-1)break;
 }
 return {N,K,out};
}
console.log({tests,runs:[[1000,58],[10000,275],[100000,1777]].map(([N,j])=>improved(N,j))});
```
