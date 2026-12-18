# A pointwise bound in the low-height 0110 chart

The [dyadic–ternary density fence](./collatz-0110-joint-dyadic-ternary-1440-density-fence.md) does not by itself exclude any specified least surviving parameter. Here is a pointwise exclusion in the same window: a hypothetical cycle in the named least-gap target-adjacency chart with largest odd site strictly below (16m−1)/3 must have

    m ≥ 1749832524535862203560718140587970159355.

The window condition is important. This is not a lower bound for arbitrary Collatz cycles.

## Match the two histories before evaluating any individual seed

After the initial trim the common parameter is t=8s, m=25339+196608s, the second mandatory site is p=45217+393216s, and the forbidden gap is (x,x+4096) with x=33913+294912s. The [inverse height fence](./collatz-0110-joint-reverse-cap-sharp-fourteen-prefix.md) introduced the named two-site test. For this computation, track interval bounds on the quotient parameter as well as the residue.

At each step write s=3s′+i in the current quotient coordinate. The candidate predecessor (2^a y−1)/3 must be integral and a ternary unit. Under the cap, a is 1,2,3: a≥4 reaches at least (16m−1)/3. The inequalities m≤predecessor<(16m−1)/3 and exclusion of the open target gap are affine. Intersect these intervals for each history, then require the two histories to have an interval in common. This is a necessary test: it does not demand compatibility of all nodes in a joint cycle, so a retained history is not a cycle witness.

After 68 backward steps there are 115344 live residue cylinders modulo 3^68=278128389443693511257285776231761. Before the literal forward pass, the least surviving s is 1114287159078168749340876173. Now inspect the first 32 lifts of each cylinder, retaining its interval bounds. This gives 3691008 integer addresses. For each, start the two named forward probes at 61118+531441s and 205496+1594323s (the [fixed forward prefix](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md)), and compare both against the original m. Every address descends within 146 further shortcut steps on at least one probe. Since every s<32·3^68 with viable backward histories was checked, any cycle in the window must have s≥32·3^68.

## Exact standalone replay

```js
function cap(C,D,depth,sub=0){
 const stats=[], DD=BigInt(D),BB=BigInt(C),k=BigInt(sub),maxA=Math.floor(Math.log2(3*C/D+1/25339));
 const MIN=(a,b)=>a===null?b:b===null?a:a<b?a:b, MAX=(a,b)=>a>b?a:b;
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);const ceil=(a,b)=>-floor(-a,b);
 function ge([l,h],a,b){if(b>0n)l=MAX(l,ceil(-a,b));else if(b<0n)h=MIN(h,floor(a,-b));else if(a<0n)return null;return h!==null&&h<l?null:[l,h];}
 function mul(ls,i,B,M,T,U){
  const out=[];
  for(const [y,Y,w,L,H] of ls){
   const subL=MAX(0n,ceil(L-i,3n)), subH=H===null?null:floor(H-i,3n);if(subH!==null&&subH<subL)continue;
   const y0=y+Y*i,y1=3n*Y;
   for(let a=1;a<=maxA;a++){
    const F=2n**BigInt(a),N=F*y0-1n;if(N%3n)continue;
    const x=N/3n,X=F*y1/3n;if(x%3n===0n&&X%3n===0n)continue;
    const q=ge([subL,subH],x-B,X-M);if(!q)continue;
    const b=ge(q,BB*B-DD*x-k-1n,BB*M-DD*X);if(!b)continue;
    for (const v of [ge(b,T-x,U-X),ge(b,x-T-4096n,X-U)])if(v)out.push([x,X,w+a,...v]);
   }
  }return out;
 }
 let cur=[{B:25339n,M:196608n,T:33913n,U:294912n, r:0n,p:[[25339n,196608n,"",1n,null]],q:[[45217n,393216n,"",1n,null]]}];
 for(let j=1;j<=depth;j++){
   const out=[];let max=0;
   for(const {B,M,T,U,r,p,q} of cur)for(let i=0n;i<3n;i++){
    const L=B+M*i,S=3n*M,R=T+U*i,V=3n*U;const A=mul(p,i,L,S,R,V);if(!A.length)continue;
    const BQ=mul(q,i,L,S,R,V);if(!BQ.length)continue;
    const P=[],Q=[];
    for(const a of A)for(const b of BQ){const l=MAX(a[3],b[3]),h=MIN(a[4],b[4]);if(h!==null&&h<l)continue;
    P.push([...a.slice(0,3),l,h]);Q.push([...b.slice(0,3),l,h]);}
    if(!P.length)continue;
    const dedup=(ls)=>[...new Map(ls.map(z=>[z.join(","),z])).values()];
    out.push({B:L,M:S,T:R,U:V,r:r+i*3n**BigInt(j-1),p:dedup(P),q:dedup(Q)});max=Math.max(max,P.length);
   }
   cur=out;stats.push([j,cur.length,max,cur.length<=10?cur.map(x=>[x.r.toString(),x.p.map(q=>q.slice(2).map(x=>x===null?null:String(x)))]):null]);if(!cur.length||cur.length>100000)break;
 }
 return {stats,cur};
}
const A=cap(16,3,68,1),P=3n**68n;
if(A.stats.at(-1)[0]!==68||A.cur.length!==115344)throw Error("reverse census");
const T=x=>(x&1n)?(3n*x+1n)/2n:x/2n;
let count=0,max=0;
for(const z of A.cur)for(let k=0n;k<32n;k++){
 const allowed=a=>k>=a[3]&&(a[4]===null||k<=a[4]);
 if(!z.p.some(allowed)||!z.q.some(allowed))continue;
 const s=z.r+P*k, m=25339n+196608n*s;
 let u=61118n+531441n*s,v=205496n+1594323n*s,j=0;
 while(u>=m&&v>=m&&j<1440){u=T(u);v=T(v);j++;}
 if(u>=m&&v>=m)throw Error("surviving point "+s);
 count++;max=Math.max(max,j);
}
if(count!==3691008||max!==146)throw Error("forward census");
if((25339n+196608n*P*32n).toString()!=="1749832524535862203560718140587970159355")throw Error("height");
```

Here the finite pass does not extrapolate a density bound to particular points: it explicitly resolves every compatible low-height address below the stated fence.
