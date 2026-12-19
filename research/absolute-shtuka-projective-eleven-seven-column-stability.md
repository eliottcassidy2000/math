# Eleven-column frame survives any seven replacements

The [five-replacement certificate](./absolute-shtuka-projective-eleven-five-column-stability.md) extends to every retained **four-column** subframe. No seven replacements improve the product 179,192,721,899,520,000, and every tie is integrally equivalent to the incumbent. Thus a better frame, if one exists, shares at most three directions with the incumbent in any unimodular chart. This is not the unrestricted optimum.

## Two joint pruning constraints

The incident-product cap 226,800 follows from deleting a new column and applying the exact ten-column optimum. Generate new directions in the primitive vertical chart using the same nearest-slope bound as the five-replacement proof. At four retained columns, up to 1380 individual candidates pass this first test.

For each retained partial product z, write B=66,367,674,777,600,000 for the mandatory local divisor at eleven columns and P=2700 B for the incumbent. Any full product is a multiple of lcm(z,B), so z/gcd(z,B)≤2700. This bound is applied both in pair preprocessing and during the search. Pair preprocessing also applies the cap to the incident product of each of the two proposed new columns. At each extension, future candidates are intersected with the selected column's compatibility list and their new incident factors against selected columns are retained. The product of the cheapest required number of these factors bounds all completions from below: each factor must be paid for its own edges to the current set, even before charging any edges between future candidates. This is safe even if the cheapest candidates cannot coexist.

The two replays give:
| Replacements | Largest individual list | Accepted search extensions | Equality receipts | Coordinate sets | Integral classes |
|---:|---:|---:|---:|---:|---:|
| 6 | 307 | 16063 | 2095 | 57 | 1 |
| 7 | 1380 | 32631 | 2415 | 110 | 1 |

All product and divisibility tests use exact integers. There is no coordinate box assumption beyond the proved incident bound.

```js


const A=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]];
const M=[1n,1n,1n,1n,2n,12n,216n,25920n,9331200n,39191040000n,790091366400000n];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const D=([a,b],[c,d])=>{const e=BigInt(a)*BigInt(d)-BigInt(b)*BigInt(c);return e<0n?-e:e;};
const prod=W=>W.reduce((s,z,k)=>s*W.slice(0,k).reduce((t,w)=>t*D(z,w),1n),1n);
const P=prod(A), cap=P/M[10];
const norm=([x,y])=>x<0||(!x&&y<0)?[-x,-y]:[x,y];
function eg(a,b){if(!b)return [a,1,0];const [g,u,v]=eg(b,a%b);return[g,v,u-Math.trunc(a/b)*v];}
function chart(K){
 const [x,y]=K[0], [g,u,v]=eg(x,y);if(Math.abs(g)!==1)throw K;
 const a=g*v,b=-g*u; // [a,x;b,y] determinant 1, last column vertical after inverse
 if(a*y-b*x!==1)throw [x,y,a,b];
 return [K.map(([c,d])=>norm([y*c-x*d,a*d-b*c])),([c,d])=>norm([a*c+x*d,b*c+y*d])];
}
function ext(K){
 const F=K.filter(([x])=>x!==0), q=F.length, res=[];
 let X=1;
 for(;;X++)if(F.every(v=>BigInt(X)**BigInt(q)*F.reduce((p,w)=>v===w?p:p*D(v,w),1n)>cap*2n**BigInt(q-1)*BigInt(v[0])**BigInt(q-1)))break;
 let Y=1;while(BigInt(Y)**BigInt(q)<=cap)Y++;
 for(let x=1;x<X;x++){
  const lo=Math.min(...F.map(([a,b])=>Math.floor(x*b/a)))-Y;
  const hi=Math.max(...F.map(([a,b])=>Math.ceil(x*b/a)))+Y;
  for(let y=lo;y<=hi;y++)if(gcd(x,y)===1){const z=[x,y];const p=K.reduce((s,w)=>s*D(z,w),1n);if(p>0n&&p<=cap)res.push([z,p]);}
 }return res.sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0);
}
function* choose(m,k,i=0,S=[]){if(!k){yield S;return}for(let j=i;j<=m-k;j++)yield*choose(m,k-1,j+1,[...S,j]);}
function canon(V){
 let best=null;
 for(const [a,b] of V)for(const [c,d] of V)if(Math.abs(a*d-b*c)===1)for(const e of [-1,1]){
  const k=JSON.stringify(V.map(([x,y])=>norm([d*x-c*y,e*(a*y-b*x)])).sort((u,v)=>u[0]-v[0]||u[1]-v[1]));
  if(best===null||k<best)best=k;
 }
 return best;
}

const base=66367674777600000n;
function valid(z){let a=z,b=base;while(b){let t=a%b;a=b;b=t;}return z/a<=2700n;}
function fast(h){
 let max=0,tests=0,ties=0,less=[],U=new Set();
 for(const S of choose(11,11-h)){
  const K0=S.map(i=>A[i]),[K,undo]=chart(K0),C=ext(K),P0=prod(K);
  if(!valid(P0))continue;
  max=Math.max(max,C.length);
  const F=C.map(([v,p],i)=>{
   let E=new Map();for(let j=i+1;j<C.length;j++){
    let [w,q]=C[j],d=D(v,w);if(d&&p*d<=cap&&q*d<=cap&&P0*p*q*d<=P&&valid(P0*p*q*d))E.set(j,d);
   }return E;
  });
  let W=[],I=[];
  function dfs(L,now){
   if(W.length===h){if(now%base!==0n)throw now;
    const V=K0.concat(W.map(i=>undo(C[i][0]))).map(norm).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    if(now<P){less.push([String(now),V]);return true;}
    ties++;U.add(JSON.stringify(V));return false;
   }
   const need=h-W.length;
   for(let a=0;a<=L.length-need;a++){
    const [j,v,Z]=L[a];let p=now*v;if(p>P||!valid(p)||Z.some((d,k)=>d*I[k]>cap))continue;
    let L2=[];if(need>1){
     const E=F[j];
     for(let k=a+1;k<L.length;k++){
      const [l,w,H]=L[k],d=E.get(l);
      if(d&&w*d<=cap&&v*d<=cap&&p*w*d<=P&&valid(p*w*d))L2.push([l,w*d,[...H,d]]);
     }
     if(L2.length<need-1)continue;
     const factors=L2.map(x=>x[1]).sort((a,b)=>a<b?-1:a>b?1:0);
     let min=p;for(let k=0;k<need-1;k++)min*=factors[k];if(min>P)continue;
    }
    tests++;for(let k=0;k<I.length;k++)I[k]*=Z[k];I.push(v);W.push(j);if(dfs(L2,p))return true;W.pop();I.pop();for(let k=0;k<I.length;k++)I[k]/=Z[k];
   }
   return false;
  }
  if(dfs(C.map((x,j)=>[j,x[1],[]]),P0))return {h,max,tests,less};
 }
 return {h,max,tests,ties,sets:U.size,isotypes:new Set([...U].map(k=>canon(JSON.parse(k)))).size,less};
}

for(const [h,m,t,e,k] of [[6,307,16063,2095,57],[7,1380,32631,2415,110]]){
 const z=fast(h);
 if(z.less.length||z.max!==m||z.tests!==t||z.ties!==e||z.sets!==k||z.isotypes!==1)throw z;
}
```
