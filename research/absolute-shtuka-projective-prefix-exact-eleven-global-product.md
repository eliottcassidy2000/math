# Exact global determinant product at eleven columns

The unrestricted eleven-column product minimum is **179,192,721,899,520,000,000**, exactly 2700 times the balanced local divisor. The frame is unique up to unimodular change, individual signs and permutation. It is the [cheapest locked ten-to-eleven extension](./absolute-shtuka-projective-ten-optimum-histories-and-eleven-extension.md). One representative is
```
(1,0),(0,1),(1,1),(1,−1),(1,2),(1,−2),(2,1),(2,−1),(1,3),(2,3),(1,4).
```

## Completeness of the search

The [correct-scale joint collision theorem](./absolute-shtuka-projective-eleven-seven-anchors-joint-collision-proof.md) forces every frame of product at most the incumbent to contain an incumbent anchor triangle. In a unimodular chart this is e₁,e₂,v with v=(1,k) for k=1,…,6 or v=(2,3),(2,5). There are eight charts, not seven. No assumption that the full competitor is close to the incumbent is needed.

Every new column's incident product is at most P/Q, where P is the incumbent and Q is the [exact ten-column minimum](./absolute-shtuka-projective-prefix-exact-ten-global-product.md): delete that column to see the bound. The nearest-slope inequality in the primitive vertical chart then bounds both coordinates relative to the three retained columns. All nonparallel primitive directions within that bound are considered. The tests are:
1. Every partial determinant product z must have lcm(z,B)≤P, with the mandatory local divisor B. The test is exactly z/gcd(z,B)≤2700.
2. For each new candidate retain all determinants against the chosen columns; their product contributes to its incident cap and its exact added cost. Precomputed pair lists and continuing intersection can only remove pairs that already violate a cap or the lcm bound.
3. The cheapest required number of current residual factors is a lower bound on any completion, since all determinants between those future columns are still omitted and are nonzero integers.
4. At full size, the product must be a multiple of B, and all receipts are compared exactly against P.

The replay exhausts every chart, finds no strict improvement, and yields 152 normalized equality receipts across the eight charts. Canonicalization by ordered unit pairs and coordinate signs gives the incumbent's one integral class. The argument uses the exhaustive finite computation, not merely stability under a fixed number of replacements.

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
 for(const AA of anchors){
  const K0=AA, [K,undo]=chart(K0),P0=prod(K), C=ext(K).filter(([v,p])=>valid(P0*p));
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


const anchors=[];
const R=[
 [[1,1],11205,1591,54],
 [[1,2],8665,941,32],
 [[1,3],7415,604,20],
 [[1,4],6667,404,10],
 [[1,5],6087,297,4],
 [[1,6],5693,216,2],
 [[2,3],5849,449,20],
 [[2,5],4853,254,10],
];
if(P!==179192721899520000000n)throw P;
for(const [v,m,n,k] of R){
 anchors.splice(0,anchors.length,[[1,0],[0,1],v]);
 const z=fast(8);
 if(z.less.length||z.max!==m||z.tests!==n||z.ties!==k||z.sets!==k||z.isotypes!==1)throw [v,z];
}
```

Every chart occurs in the incumbent, so its lone canonical equality class is the incumbent class. This is a global optimum for the ordinary integral determinant model, not a general arithmetic height theorem.
