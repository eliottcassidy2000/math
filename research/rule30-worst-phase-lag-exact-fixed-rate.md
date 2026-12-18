# The worst Rule 30 phase lag prices fixed reads

**Proved for the finite folded Rule 30 pivot −41.** Let d be the required minimum distance, so d=2t+e+1 for t errors and e flagged erasures. Every fixed bank, even with repeated offsets, must use at least
```
ceil(65536 d / 16339)
```
reads. Thus four lies require at least 37 fixed reads, and 25 lies require at least 205, strengthening the generic antipodal bounds at those budgets. This bound does not apply to adaptive queries. It does not improve the two-lie information lower bound or settle 52 reads.

## One small lag is enough

The phase tape W has period N=131072 and W(u+H)=1−W(u) for H=65536. For a phase separation q, let B_q(u)=W(u) XOR W(u+q), of period H. The exact minimum number of ones in a half period among nonzero q is w=16339, attained exactly at q=H±1. The next smallest number is 24420. Equivalently the highest nonidentity autocorrelation is 65716 and the next is 33392. The count w at just one of those two lags already proves the lower bound: for any read position the average of B_q over starting phase is w/H, so the average distance over all pairs at that lag for n nonadaptive reads is exactly nw/H. If each distance is at least d the average must be at least d. No model of independence between reads is used.

The full fixed bank of H different classes has minimum distance w. Thus w is the maximum possible distance without equivalent repeats, supporting at most 8169 wrong replies if no erasures are allowed.

## Exact behavior next to the full bank

Write B=B_(H−1). Its translate overlap is positive at every nonzero lag modulo H **except H/2**, where it is zero. Thus if k missing classes are removed from the full bank:
- k=1 costs exactly one in minimum distance.
- k=2 costs just one iff the two omitted classes are H/2 apart; every other pair costs two.
- For k=3 or 4 the best achievable cost is two. Choose the omitted classes in one or two H/2-separated pairs, plus a singleton if needed, so no phase sees more than two of the omitted reads at the worst lag. Any set of at least three has a non-H/2 pair, hence some phase loses two reads. The two worst lags have translated copies of the same B, so their maxima match. The second-lag gap 8081 means no other phase lag can compete in these small deletion cases.

## Repeated offsets: eventual exact arithmetic period

If repeats are allowed as distinct physical reads, let n(d) be the optimal fixed length. Appending one full bank gives n(d+w)≤n(d)+H; repeating full banks gives n(d)≤H ceil(d/w). The nonnegative integer defect w n(d)−H d is bounded and nonincreasing along each residue class of d modulo w. It stabilizes, so eventually n(d+w)=n(d)+H, and n(d)=(H/w)d+O(1). This is a period in required distance, not the Rule 30 time period.

There is also an equality rigidity check. The period-H transform of B has no zero in F_786433, so its integer circulant is nonsingular. If the distance lower bound is attained without any rounding slack, the average at the worst lag must equal every phase distance there. The read multiplicity vector then has constant convolution with B, forcing it to be uniform. Conversely a uniform bank attains equality. The finite-field transform used to establish invertibility is an integer determinant certificate, not merely a numerical nonzero.

## Independent replay

~~~js
const N=131072,H=N/2,p=786433,g=10,W=new Uint8Array(N); let x=1n;
for(let t=0;t<N;t++){W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
for(let i=0;i<H;i++)if(W[i]===W[i+H])throw Error("half period");
const pow=(x,k)=>{let y=1;for(;k;k>>=1,x=x*x%p)if(k&1)y=y*x%p;return y};
for(let i=2;i*i<=p;i++)if(p%i===0)throw Error("prime");
if(pow(g,(p-1)/2)===1||pow(g,(p-1)/3)===1)throw Error("primitive");
function ft(a,inv){
 const n=a.length;
 for(let i=1,j=0;i<n;i++){let d=n>>1;for(;j&d;d>>=1)j^=d;j^=d;if(i<j)[a[i],a[j]]=[a[j],a[i]];}
 for(let b=2;b<=n;b*=2){let r=pow(g,(p-1)/b);if(inv)r=pow(r,p-2);for(let i=0;i<n;i+=b){let w=1;for(let j=i;j<i+b/2;j++){const u=a[j],v=a[j+b/2]*w%p;a[j]=(u+v)%p;a[j+b/2]=(u-v+p)%p;w=w*r%p;}}}
 if(inv){const z=pow(n,p-2);for(let i=0;i<n;i++)a[i]=a[i]*z%p;}
}
function corr(a){
 const n=a.length;ft(a,false);const b=Uint32Array.from(a,(x,i)=>x*a[(n-i)&(n-1)]%p);ft(b,true);return b;
}
const c=corr(Uint32Array.from(W,b=>b?p-1:1));const l=[];let a=-N,b=-N;
for(let i=1;i<N;i++){const r=c[i]>p/2?c[i]-p:c[i];if(r>a){b=a;a=r;}else if(r<a&&r>b)b=r;}
for(let i=1;i<N;i++)if(c[i]===a)l.push(i);
if(a!==65716||b!==33392||l.join(",")!=="65535,65537")throw Error("lags");
const B=Uint32Array.from({length:H},(_,u)=>W[u]^W[(u+H-1)&(N-1)]);
if(B.reduce((x,y)=>x+y,0)!==16339)throw Error("weight");
const F=B.slice();ft(F,false);if(F.includes(0))throw Error("rank");
const C=corr(B.slice());const z=[];
for(let i=1;i<H;i++)if(C[i]===0)z.push(i);
if(z.join(",")!=="32768")throw Error("overlap");
~~~

The arithmetic uses small exact products modulo p (well below 2^53), and the autocorrelation values have magnitude at most N<p/2. The circular Fourier computation is adapted from [Shannon's exact zero-correlation census](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md). The fixed-budget force comes instead from the *most positive* correlation, not from the zero-correlation clique. The [Krawtchouk middle-window family](rule30-parametric-antipodal-krawtchouk-window.md) is a complementary constraint without any tape lag information.
