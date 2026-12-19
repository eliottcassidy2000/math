# The full integer frontier of the 8,192-gap Gilbreath reader

The [supported price frontier](https://github.com/eliottcassidy2000/math/blob/d817f8c84e0704d609811b4aa71a981a10785433/research/euler-gilbreath-hybrid-anchor-price-frontier.md) misses **16 nondominated integer budgets**. For the valid uncontracted observer, all 137 nondominated pairs are determined by the following rule:

1. Linearly interpolate the lower hull at anchor count A using vertices
   `(0,222),(1,182),(5,168),(11,150),(17,135),(25,119),(41,95),(112,24),(160,0)`.
2. Round the gap coordinate up. At A=2,4,6 add two gaps; at A=8,10 add one gap. These are the only five exceptions to simple rounding.
3. Keep every pair from A=0 through 112, and the even anchor counts from 114 through 160. The removed odd budgets repeat the immediately previous lower budget, and A>160 is dominated by (160,0).

In particular the unsupported but efficient points are at anchor counts 2,4,6,8,10,12,14,16,26,28,30,32,34,36,38,40. No linear price on the two kinds of reads selects any of those points, even though those budgets are genuine options when there is a hard anchor cap. This uses no two-row contraction and does not certify any of the measured interior colors from primes.

## Keep the anchor count instead of a price

Take the [26-state open-block scanner](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md). Instead of one scalar minimum or a bitset of anchor counts at one price, keep the minimum gap charge separately at each completed anchor count a and each open state. Starting a block does not change a, closing subtracts the actual recorded refund and increases a by one, and terminating at any completed prefix pays for the individually marked unanchored suffix. Each transition depends only on the existing state and cost, so dropping a higher gap charge at the *same* anchor count loses no result. A final anchor beyond the last marked position can be moved back to that boundary or dropped if redundant; either way the small-gap optimum with an **at-most** anchor budget is represented. More than 160 anchors cannot improve on zero gaps.

The runtime is O(26·160·M) with rolling arrays, where M is the number of positions through the last marked half-gap. The exact table is nonincreasing throughout 0,…,160, so the value at A from the calculation already equals the at-most minimum. The following verifies all of the compact formula. Use the previous replay through its source allowances, stopping immediately before `function lin(need,allow,q)`; replace its remaining text with:

~~~js

const B=160,infG=16384,M=need.lastIndexOf(1)+1,arr=()=>new Int16Array(B+1).fill(infG);
const models=[0,1,2,3,4].map(t=>{
 const C=Array.from({length:4},(_,i)=>t===4?0:Math.floor(t/(i+1))),S=[1];
 for(let j=0;j<4;j++)S.push(S[j]*(C[j]+1));
 const states=Array.from({length:S[4]},(_,s)=>C.map((x,i)=>Math.floor(s/S[i])%(x+1)));
 const next=states.map((v,s)=>v.map((a,j)=>a<C[j]?s+S[j]:s));
 const reward=states.map(v=>{let u=t,r=0;for(let j=0;j<4;j++){const f=Math.min(v[j],Math.floor(u/(j+1)));r+=f;u-=f*(j+1);}return r;});
 return {t,next,reward,open:states.map(arr)};
});
let dp=arr(),best=arr(),tail=need.reduce((s,u)=>s+u,0);dp[0]=0;best[0]=tail;
for(let j=0;j<M;j++){
 const nd=arr();tail-=need[j];
 for(const m of models){
  const {t,next,reward,open}=m;
  for(let a=0;a<B;a++)open[0][a]=Math.min(open[0][a],dp[a]);
  const force=need[j]&&allowed[j]<t;const c=t===4?need[j]:+(q[j]>0||force);
  const dst=open.map(arr);
  for(let s=0;s<open.length;s++){
   const u=!force&&q[j]>0?next[s][q[j]-1]:s;
   for(let a=0;a<B;a++)dst[u][a]=Math.min(dst[u][a],open[s][a]+c);
  }
  for(let u=0;u<dst.length;u++)for(let a=0;a<B;a++)
   nd[a+1]=Math.min(nd[a+1],dst[u][a]-reward[u]);
  m.open=dst;
 }
 for(let a=1;a<=B;a++)best[a]=Math.min(best[a],nd[a]+tail);
 dp=nd;
}
return [...best];
})();

const hull=[[0,222],[1,182],[5,168],[11,150],[17,135],[25,119],[41,95],[112,24],[160,0]],
  fixes=new Map([[2,2],[4,2],[6,2],[8,1],[10,1]]);
let nd=0,unsupported=[];
for(let a=0;a<=160;a++){
 const j=hull.findIndex(([x])=>x>=a),[x,y]=hull[Math.max(j-1,0)],[z,w]=hull[j];
 const den=z===x?1:z-x, num=z===x?y:y*(z-a)+w*(a-x);
 if(result[a]!==Math.ceil(num/den)+(fixes.get(a)||0))throw Error("gap "+a);
 const keep=a===0||result[a]<result[a-1];
 if(keep!==(a<=112||a%2===0))throw Error("dominance "+a);
 if(keep){nd++;if(result[a]*den>num)unsupported.push(a);}
}
if(nd!==137||unsupported.join()!=="2,4,6,8,10,12,14,16,26,28,30,32,34,36,38,40")
 throw Error("frontier");
~~~

Archive links: [Ferrers hybrid corners](https://github.com/eliottcassidy2000/math/blob/c2ce0d59e63dbc1f5dc16960154522464d8b441f/05-knowledge/results/ferrers_noise_triangular_corner_hybrid_20261210/README.md) distinguish two read currencies; [the named Gilbreath prefix banks](https://github.com/eliottcassidy2000/math/commit/a6ac64b8) distinguish a local optimum from a hard shared-resource cap; [the Rule 126 transport frontier](https://github.com/eliottcassidy2000/math/commit/303039e) illustrates that consecutive tradeoff points need not be captured by a single extreme price. The present table applies only to the finite valid observer with supplied colors.
