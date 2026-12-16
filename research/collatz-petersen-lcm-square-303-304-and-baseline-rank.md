# Paired Petersen cells at 303/304 wraps, with baseline ranks 8/9

The [least-common-multiple bank](https://github.com/eliottcassidy2000/math/blob/a8e4b400c4284cd3a87c3b4e60d12d5e1e195d68/research/collatz-petersen-lcm-balanced-square-304-305.md) can be compressed one wrap further: **303 on the plus rail and 304 on the minus rail**. In the twelve-coefficient windows [297,308] and [298,309] these caps are exact for the common-root construction using a multiple of the two named endpoint coefficients. At those caps, with the *least* multiples, the minimum baseline ranks are **8 and 9** respectively. This is a finite coefficient-window optimum, not a lower bound for arbitrary affine layouts or one-cell calibrated banks.

## Square construction and algebraic tariff

Use coefficient lists in the replay, m_i=a_i UV−d_i with d_i=(h a_i−r) mod 1536 in [0,11]. Here (r,h)=(297,1) or (1227,1535). For each edge let L be the lcm of its two endpoint coefficients; no third chosen coefficient divides L. Let Y be the largest L across the fifteen edges and choose
```
U=1536 Y T+1,  V=1536 T+h.
primary cell    (U,L V)
calibration cell (U−1,L(V+1)).
```
The two products are LUV and L(U−1)(V+1), and the latter is slightly larger for large T. The primary straddles the lower and upper endpoints exactly as in the original bank. The increase is O(T), whereas the margin to the other limiting quotient boundaries grows as T², unless that boundary is exactly an intended one. At those intended boundaries the increase eventually exceeds the fixed strip width. Thus the calibration cell reads the lower quotient for both possible orders. The two cells are physically distinct, and all products are distinct for large T because the fifteen leading slopes are distinct. There is no need to balance each L separately: the side scales already balance the maximum possible L. As T tends to infinity the squared common-square radius divided by the minimum order tends to Y/min(a_i), strictly below 304 or 305. The replay verifies both rails exactly at T=100000.

For each edge its calibration word as a function of the hidden scale is the ten-bit vector with entries floor(L/a_i) modulo two, after removing known product parity. At the reported ranks, a basis of 8 or 9 selected calibration vectors recovers the other baselines by XOR, without identifying the scale. Thus the **noiseless** full calibrated edge word takes 23 or 24 reads using this linear method, instead of 30 paired reads. When replies may be wrong, a shared calibration error can spread to multiple edge bits; the rank statement is not a new fault-tolerant calibration budget. Compare [threshold calibration with whole-cell errors](https://github.com/eliottcassidy2000/math/blob/6e7db483ebd78de1f44f917cdfd4891f6730ff77/research/collatz-petersen-shared-threshold-calibration.md).

## Exact window search

Choose any ten of the twelve coefficients. For two chosen coefficients an edge is eligible exactly when their least common multiple is below the product cap and no third chosen coefficient divides that lcm. Necessity holds even when using a higher multiple: a third divisor of the least multiple would divide any higher multiple, and increasing the product cannot help the cap. In these windows all shifts lie in [0,11], so exact multiples at the primary product activate their strips. This necessity is for the indicated multiple scheme, not arbitrary offset or non-multiple calibration constructions. Search for a Petersen embedding in this eligible graph.

By vertex transitivity place the minimum coefficient at vertex 0. Its three neighbor labels 1,4,5 can be put in increasing order since the vertex stabilizer acts as S3 on those neighbors. For instance, in the representation by two-subsets of five symbols, these neighbors are the three pairs from the complementary three symbols. The remaining labels are exhausted without additional symmetry restrictions. Each winning cap leaves two canonical placements under this partial reduction; the preceding cap leaves none. Compute the minimum binary rank over both placements, using the ten-bit calibration vectors described above.

```js
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
const N=Array.from({length:10},(_,i)=>E.flatMap(([a,b])=>a===i?[b]:b===i?[a]:[]));
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function rank(B){const b=[];for(let x of B){for(let i=9;i>=0&&x;i--)if(x>>i&1){if(b[i])x^=b[i];else{b[i]=x;break;}}}return b.filter(Boolean).length;}
function solve(start,W){
 const C=Array.from({length:12},(_,i)=>start+i), P=C.map((u,i)=>C.map((v,j)=>{const L=lcm(u,v),forb=C.reduce((s,a,k)=>k!==i&&k!==j&&L%a===0?s|1<<k:s,0);return [L,forb];}));
 let best=null, count=0;
 for(let e=0;e<12;e++)for(let f=e+1;f<12;f++){
 const mm=4095^(1<<e)^(1<<f), bag=C.flatMap((_,i)=>mm>>i&1?[i]:[]), m=C[bag[0]];
 const Adj=C.map((a,i)=>C.reduce((s,b,j)=>i!==j&&(mm>>j&1)&&!(P[i][j][1]&mm)&&P[i][j][0]<(W+1)*m?s|1<<j:s,0));
 if(bag.some(i=>N[0].length>Adj[i].toString(2).replaceAll("0","").length))continue;
 const V=Array(10).fill(-1);V[0]=bag[0];const order=[1,4,5,2,3,6,7,8,9];
 function rec(d,free){
  if(d===9){
   count++;const A=V.map(i=>C[i]),Q=E.map(([i,j])=>P[V[i]][V[j]][0]),Y=Math.max(...Q),R=rank(Q.map(q=>A.reduce((s,a,i)=>s|((Math.floor(q/a)&1)<<i),0)));
   if(!best||R<best.R||R===best.R&&Y/m<best.Y/best.m)best={A,Q,Y,m,R};
   return;
  }
  const i=order[d];let opts=free;
  for(const j of N[i])if(V[j]>=0)opts&=Adj[V[j]];
  for(let b=opts;b;b&=b-1){const x=31-Math.clz32(b&-b);if(d>0&&d<3&&x<V[order[d-1]])continue;V[i]=x;rec(d+1,free^(1<<x));V[i]=-1;}
 }
 rec(0,mm^(1<<bag[0]));
 }
 return {count,best};
}
for(const [r,h,s,w,dim] of [[297,1,297,303,8],[1227,1535,298,304,9]]){
 const {count,best}=solve(s,w);if(count!==2||!best||best.R!==dim||solve(s,w-1).count)throw Error("search");
 const {A,Q,Y}=best, U=153600000n*BigInt(Y)+1n,V=153600000n+BigInt(h),M=U*V;
 const m=A.map(a=>{const d=((a*h-r)%1536+1536)%1536;if(d>11)throw Error("shift");return BigInt(a)*M-BigInt(d);});
 const R=U>BigInt(Y)*(V+1n)?U:BigInt(Y)*(V+1n);
 if(R*R>=BigInt(w+1)*m.reduce((a,b)=>a<b?a:b)||m.some(a=>a%1536n!==BigInt(r)))throw Error("cap");
 const rows=new Set();
 Q.forEach((q,j)=>{
 const L=BigInt(q),p=L*M,b=L*(U-1n)*(V+1n);
 if(b<=p||rows.has(p)||rows.has(b))throw Error("distinct");
 rows.add(p);rows.add(b);
 m.forEach((n,i)=>{
 const flip=E[j].includes(i)?1n:0n;
 if(p/n-p/(n+12n)!==flip||p/n!==b/n||b/n!==b/(n+12n))throw Error("parity");
 });
 });
 console.log(r,w,dim,A,Q);
}
```
