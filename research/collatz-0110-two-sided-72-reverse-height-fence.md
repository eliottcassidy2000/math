# Check both forward exits in the low-height 0110 chart

Extend the [68-step pointwise cutoff](./collatz-0110-low-height-68-reverse-four-duodecillion-floor.md) to 72 backwards steps on the same parameter. The new forward test uses both forbidden exits: dropping below the marked minimum m or visiting an **odd** site at least (16m−1)/3. (The latter test does not apply to intermediate even sites.) At depth 72 there are 119016 ternary cylinders. Their first 32 lifts give 3808512 tested parameters. Of these 1844887 first fail by descent and 1963625 first fail by an odd excursion above the cap. Both tests together resolve all inputs in at most eight further shortcut steps after the fixed prefixes.

Consequently a cycle satisfying the named low-height chart must have minimum m at least 141736434487404838488418169387625580880635. The 81-fold gain over the previous cutoff is the four new ternary digits; the upper exit saves work, rather than claiming the descent estimate alone improved. The same affine cap and first-hit marks are retained. No claim about cycles outside this height window.

```js
const result=  (()=>{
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
   cur=out;stats.push([j,cur.length,max,cur.length<=10?cur.map(x=>[x.r.toString(),x.p.map(q=>q.slice(2).map(x=>x===null?null:String(x)))]):null]);if(!cur.length||cur.length>1000000)break;
 }
 return {stats,cur};
}(()=>{
const A=cap(16,3,72,1),d=A.stats.at(-1)[0],P=3n**BigInt(d);
const T=x=>(x&1n)?(3n*x+1n)/2n:x/2n;
let count=0,max=0;const dist={};
for(const z of A.cur)for(let k=0n;k<32n;k++){
 const allowed=a=>k>=a[3]&&(a[4]===null||k<=a[4]);
 if(!z.p.some(allowed)||!z.q.some(allowed))continue;
 const s=z.r+P*k, m=25339n+196608n*s;
 let u=61118n+531441n*s,v=205496n+1594323n*s,j=0,why=0;
 while(j<=1440){if(u<m||v<m){why=1;break;}if(3n*u>=16n*m-1n&&(u&1n)||3n*v>=16n*m-1n&&(v&1n)){why=2;break;}u=T(u);v=T(v);j++;}
 if(!why)throw Error("surviving point "+s);
 count++;max=Math.max(max,j);dist[why]=(dist[why]??0)+1;
}
return {d,classes:A.cur.length,count,max,dist,height:String(25339n+196608n*P*32n),stats:A.stats.slice(-7).map(t=>t.slice(0,3))};
})()
})();
if(result.classes!==119016||result.count!==3808512||result.max!==8||result.dist[1]!==1844887||result.dist[2]!==1963625)throw Error(JSON.stringify(result));
```
