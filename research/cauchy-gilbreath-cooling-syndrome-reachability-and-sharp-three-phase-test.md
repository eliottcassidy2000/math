# Boundary phases are all reachable at a uniform cutoff, but are not all slow

In the anchored checkpoint at 299,903, the phase that minimizes the renewed guard after three appends is **not** the phase that can take longest to cool. Exact cap-64 enumeration quantifies both. It also shows where conditioning can help: **no parity phase can be discarded merely as unreachable at a fixed uniform cutoff**. One must condition on an actual event such as having remained hot late, or on a reported launch parity.

## Reachability at any fixed depth

Let y(d) be the vector of parities on the first k appended edges at common depth d and b(d) the old edge parity. The update is
```
y(d+1)=(I+L)y(d)+b(d)e₁
```
over F₂, where L sends a coordinate to the next edge. The triangular matrix I+L has unit diagonal, hence the initial launch parity and y(d) are in affine bijection. The initial parity word is unrestricted for integer half-gaps in [0,H] with H≥1.

The first k cells of the newest edge starting at depth d are another affine (indeed binary Pascal) encoding of the same y(d): y_r(d)=Δ^(k−r)y_k(d) with Δ=1+S, r=1,…,k. These equations are triangular in the first k cells by their distinct maximum shift k−r, each with coefficient one. Thus every seed of the published renewal kernel occurs. If d certifies cooling **for all** capped launches, each such parity seed is realized by an actual binary suffix, including its triangular extension; the worst-phase minimum in that fixed-start model is genuinely sharp. This does not imply that the minimum phase can be the same phase that realized a slow earlier cooling event.

## Exact joint test at 299,903

Number the three launch bits with the first append least significant. D is the earliest common depth after which **all launches in that parity class** are binary. The original edge is binary from depth 8. Enumerating every integer input triple in [0,64]^3 gives:

| mask | D | one attaining tuple | renewal at depth 146 | renewal at its own D |
|---:|---:|---|---:|---:|
| 0 | 113 | (2,0,64) | 12,822 | 12,839 |
| 1 | 107 | (1,64,36) | 12,808 | 12,830 |
| 2 | 128 | (2,1,64) | 12,840 | 12,847 |
| 3 | 146 | (3,1,64) | 12,940 | 12,940 |
| 4 | 111 | (2,0,63) | 13,022 | 13,040 |
| 5 | 106 | (1,64,1) | 13,036 | 13,054 |
| 6 | 127 | (2,1,63) | 13,004 | 13,016 |
| 7 | 143 | (3,1,63) | 12,904 | 12,907 |

The slowest phase is mask 3. The weakest reserve is mask 1 at either the uniform or the phase-specific cutoff. Using the two jointly gives a minimum 12,830 rather than 12,808. In particular, if the strip was still hot just before depth 143, the phase must be 3 or 7, so its reserve at depth 146 is at least **12,904**, not 12,808. This is an entrance-state test, not a claim of a new overall batch-count record.

## Integer replay
```js
const X=299903,U=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!U[p]){
  if(p>2)P.push(p);
  for(let j=p*p;j<=X;j+=p)U[j]=1;
}
const B=new Uint8Array(P.length-1);
for(let j=1;j<P.length;j++){
  let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j;i++){let y=x;x=Math.abs(x-B[i]);B[i]=y;}
}
if(B.subarray(8).some(x=>x>1))throw Error("wrong entrance");
const T=new Int32Array(8),W=Array(8);T.fill(-1);
for(let x=0;x<=64;x++)for(let y=0;y<=64;y++)for(let z=0;z<=64;z++){
  const m=(x&1)+2*(y&1)+4*(z&1);
  let a=x,b=y,c=z,t=0;
  for(;t<B.length;t++){
    if(t>=8&&Math.max(a,b,c)<=1)break;
    c=Math.abs(c-b);b=Math.abs(b-a);a=Math.abs(a-B[t]);
  }
  if(t>T[m]){T[m]=t;W[m]=[x,y,z];}
}
if(String(T)!=="113,107,128,146,111,106,127,143")throw Error(T);
for(let m=0;m<8;m++){
  let v=Uint8Array.from(B,x=>x&1);
  for(let j=0;j<3;j++){
    const w=new Uint8Array(v.length+1);w[0]=(m>>j)&1;
    for(let i=0;i<v.length;i++)w[i+1]=w[i]^v[i];
    v=w;
  }
  const sum=d=>v.subarray(d).reduce((s,x)=>s+x,0);
  console.log(m,T[m],W[m],sum(146),sum(T[m]));
}
```

The distinction is between unconditional phase reachability and conditional phase reachability. It holds for this finite anchored checkpoint and imposes no bound on later actual prime gaps.
