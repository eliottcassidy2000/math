# How high must a symmetric failure jump to lose two degrees?

[Euler's height-two census](https://github.com/eliottcassidy2000/math/blob/d759a7c103b249d94e62a624f60bc0fdb2f0d8e3/research/euler-symmetric-omission-height-two-degree-census-35.md) and [Hardy's extension through 48](https://github.com/eliottcassidy2000/math/blob/6c2fd2caa81ff402dcb85aac646867164dbcf0fc/research/hardy-gilbreath-symmetric-height-two-even-degree-census-through48.md) ask how much degree can disappear with fixed terminal height 2. Invert the question: at even order k, keep all proper layers binary and impose degree ≤k−2. What is the least possible terminal height H≥2?

**Exact census:** for every even 4≤k≤56 the answer is **k−1**, except **k=10**, where it is **7**. In particular the height-two minimum degree remains k−1 through 56. The weight polynomial binom(w−1,k−2) supplies height k−1 at every even order: its only proper 1-layers are 0 and k−1. At k=10 a better witness uses proper 1-layers 1,4,5,8 and terminates at 7; its Newton coefficients are 0,1,−2,3,−3,1,3,−7,7,0,0.

There is also an infinite sharp subfamily. If k−1=p is an odd prime, then the [prime-power shift test](https://github.com/eliottcassidy2000/math/blob/f15c78f90764ba11e60ea9b1a125633bd4fddb3d/research/gauss-gilbreath-symmetric-omission-prime-power-degree-barrier.md) gives H≡h(1) mod p whenever degree ≤k−2=p−1. The smallest overflowing possibility is p, attained by the two-layer construction. This part uses no census. The finite result also covers k−1=49,51,55, where that prime shift does not by itself force the observed answer.

## Paired exact search

Degree ≤k−2 means that the two final Newton coefficients vanish. Pair the k proper layers j and k−1−j. Their coefficients in the signed row k−1 are opposite, so their *difference* is a ternary variable in {−1,0,1}. First meet in the middle on those variables to solve this signed row exactly. A nonzero difference fixes both bits of its pair; a zero difference still allows both or neither. Now solve the other row on the shared variables: a free pair adds the sum of its two signed row-k coefficients, which is generally nonzero. The least terminal H≥2 is the closest total row-k sum to −2 from below. Compute that by sorting half of the free-pair subset sums and using exact predecessor search for the others.

At widths 50,52,54,56 the only solution to the first (ternary) test is the all-zero difference. Thus a degree drop of two forces reflection of the proper layers at these orders, even though the degree-(k−1) optimizers need not be reflected. The abstract height tables are not claimed realizable by any particular omission tape.

```js
function B(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function even(k){const m=k/2,C=[],W=[];
 for(let j=0;j<m;j++){const sg=j%2?-1n:1n;C.push(sg*B(k-1,j));W.push([sg*B(k,j),-sg*B(k,j+1)]);}
 const L=new Map(),h=Math.floor(m/2);
 function walk(j,t,s,v,cb){if(j===t){cb(s,v);return;}for(let e=-1;e<=1;e++)walk(j+1,t,s+BigInt(e)*C[j],v*3+e+1,cb);}
 walk(0,h,0n,0,(s,v)=>{let a=L.get(s);if(!a)L.set(s,a=[]);a.push(v);});
 let n=0,tested=0,w=null,best=null;
 function support(a,b){
  const e=Array(m);for(let j=h-1;j>=0;j--){e[j]=a%3-1;a=Math.floor(a/3);}for(let j=m-1;j>=h;j--){e[j]=b%3-1;b=Math.floor(b/3);}
  let f=0n,fix=[],opt=[];
  for(let j=0;j<m;j++)if(e[j]===0)opt.push(j);else{const u=e[j]===1?0:1;f+=W[j][u];fix.push(u===0?j:k-1-j);}
  const g=opt.length>>1,A=new Map();
  const gw=(i,t,s,z,cb)=>{if(i===t){cb(s,z);return;}const j=opt[i];gw(i+1,t,s,z,cb);gw(i+1,t,s+W[j][0]+W[j][1],z+(1<<i),cb);};
  gw(0,g,0n,0,(s,z)=>A.set(s,z));
  const aa=[...A.keys()].sort((a,b)=>a<b?-1:a>b?1:0);
  gw(g,opt.length,0n,0,(s,z)=>{
   let t=-2n-f-s,lo=0,hi=aa.length;
   while(lo<hi){const c=(lo+hi)>>1;if(aa[c]<=t)lo=c+1;else hi=c;}
   if(!lo)return;let y=aa[lo-1],H=-(f+s+y);if(best!==null&&best<=H)return;
   best=H;const q=A.get(y);w=fix.concat(opt.flatMap((i,j)=>(z|q)>>j&1?[i,k-1-i]:[])).sort((a,b)=>a-b);
  });
 }
 walk(h,m,0n,0,(s,v)=>{const t=L.get(-s);if(t){n+=t.length;for(const u of t){support(u,v);tested++;}}});
 return {k,n,tested,H:String(best),w};
}
for(let k=4;k<=56;k+=2){
 const a=even(k);if(a.H!==String(k===10?7:k-1))throw Error(JSON.stringify(a));
 if(k>=50||k===10)console.log(a);
}
```
