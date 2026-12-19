# The eleven-column locked extension is stable under any two replacements

Take the frame obtained by [the cheapest locked extension of the ten-column optimum](./absolute-shtuka-projective-ten-optimum-histories-and-eleven-extension.md). Its product is P=179,192,721,899,520,000, or 2700 times the local divisor. It cannot be improved by replacing any two columns, even with arbitrary primitive integral vectors. An equally cheap frame in that neighborhood is always equivalent by a unimodular map, signs and relabeling. This is a two-replacement theorem, not an unrestricted eleven-column minimum.

For each of the 55 retained nine-column subframes K, take a unit pair as coordinates (the replay finds one in every case). If new columns z,w finish with product ≤P, deletion of w leaves a ten-column product at least Q=790,091,366,400,000 by the [unrestricted optimum](./absolute-shtuka-projective-prefix-exact-ten-global-product.md). Consequently the product of determinants of w against K is at most P/Q=226,800, since its additional determinant against z is a nonzero integer. The identical bound applies to z. In a unit chart, retained K has a vertical direction and eight different finite slopes. For new z=(x,y) choose x>0 and exempt the closest finite slope. Its determinant has magnitude at least 1. For every other slope the difference is at least half its distance from the exempt slope. Thus
```
incident_K(z) ≥ x^8/128 · min_j [∏_(i≠j)|det(K_i,K_j)| / |K_j.x|^7]
```
where i,j range over the finite slopes. This bounds x by exact integer tests. Also, once y is at least Y beyond the scaled range of old slopes, all eight finite determinants have magnitude ≥Y, where Y is the first integer with Y^8>226,800. The replay keeps at most ten candidate directions per retained frame and checks all their unordered pairs, including their mutual determinant. Any one-column replacement is included by reinserting one of the two deleted columns. There are 77 equality receipts, giving five distinct labelled-coordinate sets, all in one equivalence class.

```js

const A=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const D=([a,b],[c,d])=>BigInt(Math.abs(a*d-b*c));
const prod=W=>W.reduce((s,z,k)=>s*W.slice(0,k).reduce((t,w)=>t*D(z,w),1n),1n);
const P=prod(A),Q=790091366400000n;
const norm=([x,y])=>x<0||(!x&&y<0)?[-x,-y]:[x,y];
function chart(K){
 for(let i=0;i<K.length;i++)for(let j=i+1;j<K.length;j++)if(D(K[i],K[j])===1n){
  const [a,b]=K[i],[c,d]=K[j],sg=a*d-b*c;
  return [K.map(([x,y])=>norm([sg*(d*x-c*y),sg*(a*y-b*x)])),([x,y])=>norm([a*x+c*y,b*x+d*y])];
 }
 throw K;
}
function ext(K,cap){
 const F=K.filter(([x])=>x!==0), res=[];
 if(F.length!==8||!K.some(([x,y])=>x===0&&y===1))throw K;
 let X=1;
 for(;;X++){
  if(F.every(v=>BigInt(X)**8n*F.reduce((p,w)=>v===w?p:p*D(v,w),1n)>cap*128n*BigInt(v[0])**7n))break;
 }
 let Y=1;while(BigInt(Y)**8n<=cap)Y++;
 for(let x=1;x<X;x++){
  const lo=Math.min(...F.map(([a,b])=>Math.floor(x*b/a)))-Y;
  const hi=Math.max(...F.map(([a,b])=>Math.ceil(x*b/a)))+Y;
  for(let y=lo;y<=hi;y++)if(gcd(x,y)===1){const z=[x,y];const p=K.reduce((s,w)=>s*D(z,w),1n);if(p>0n&&p<=cap)res.push([z,p]);}
 }
 return [res,X,Y];
}
function run(){
 let good=new Map(), sizes=[],hits=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const V=A.filter((_,k)=>k!==i&&k!==j),P0=prod(V),[K,undo]=chart(V),[C,X,Y]=ext(K,P/Q);
  sizes.push([C.length,X,Y]); // Since removal of either new column leaves ten, its complement product P0 times the other incident product is >=Q.
  for(let a=0;a<C.length;a++)for(let b=a+1;b<C.length;b++){
   const [z,s]=C[a],[w,t]=C[b],p=P0*s*t*D(z,w);if(p===0n||p>P)continue;
   if(p<P)throw [i,j,z,w,String(p)];
   const B=[...V,undo(z),undo(w)].sort((a,b)=>a[0]-b[0]||a[1]-b[1]);good.set(JSON.stringify(B),B);hits++;
  }
 }
 return [good,sizes,hits];
}
function canon(A){let best=null;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
 const [a,b]=A[i],[c,d]=A[j], det=a*d-b*c;if(Math.abs(det)!==1)continue;
 for(const s of [-1,1])for(const t of [-1,1]){
  const U=A.map(([x,y])=>{let u=s*(d*x-c*y)*det,v=t*(a*y-b*x)*det;if(u<0||(!u&&v<0)){u=-u;v=-v;}return [u,v];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const k=JSON.stringify(U);if(best===null||k<best)best=k;
 }
}return best;}

const [G,S,H]=run();
const C=[...new Set([...G.values()].map(canon))];
if(P!==179192721899520000000n || H!==77 || G.size!==5 || Math.max(...S.map(x=>x[0]))!==10 || C.length!==1)throw [H,G.size,C];
```
