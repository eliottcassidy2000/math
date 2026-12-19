# Hard anchor budgets after two-sided Gilbreath propagation

I combined [Ramanujan's depth-16 two-sided color propagation](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md) with [Cauchy's hard-budget scanner](https://github.com/eliottcassidy2000/math/blob/8400229203fa5af97e50bde67214bbd8af1fad5c/research/cauchy-gilbreath-anchor-hard-cap-unsupported-frontier.md). On the measured 8,192 half-gaps starting at prime 3, the tightened independent-interval model has **75 nondominated splits; 12 are invisible to every positive anchor price**. Every split (k,74−k) for **21 ≤ k ≤ 46** attains the minimum total; there are no other ties. Zero anchors costs 214 gaps, one anchor costs 104, two cost 103, and 100 anchors suffice with no exact gaps. The largest drop is the first anchor, which saves 110 named gaps.

| Additional anchors allowed | 0 | 1 | 2 | 3 | 10 | 21 | 46 | 48 | 50 | 100 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Exact gaps needed | 214 | 104 | 103 | 92 | 73 | 53 | 28 | 27 | 25 | 0 |

The unsupported split list is (2,103), (4,91), (6,83), (8,78), (10,73), (12,68), (14,64), (16,61), (18,58), (20,55), (48,27), (49,26). In particular the very first two-anchor optimum cannot be obtained by any price, even after tightening.

## Why the scanner remains exact

For gap i, the propagated lower endpoint L_i defines its nonnegative quotient q_i=(g_i−L_i)/8. In a block closed by two known primes, the anchor distance determines the sum of the q_i. Suppose t is a ceiling on the residual quotient sum after individually reading selected gaps. Each needy site with allowance below t must be read. Read all other positive quotients provisionally, then refund the largest number whose actual quotient sum is at most t; the refund maximizer takes the smallest positive quotients first. Non-forced zeros cost nothing. This gives the exact block cost at each t, because an unread site's largest possible quotient is the lesser of its interval cap and the residual sum. That maximum is attainable by distributing the remainder among the other independent intervals. The finite search uses t=0,1,2,3 plus the case reading all needy sites: all quotient caps are at most 4, so t≥4 cannot avoid a needy read. For t<4, the count of refundable quotient j may be saturated at floor(t/j) without changing the refund. For the final unanchored suffix every needy site must be read.

The 26 states thus retain the histogram of **actual excesses over the new lower endpoints**, not the old residues. A vector indexed by how many anchors have been paid yields the exact integer frontier. The scanner can stop opening anchors past the last needy site: moving a last such anchor back to that site's right endpoint only removes nonnegative quotient budget. The finite 223-entry cap is sufficient because the replay reaches zero gap reads at 100 anchors. The hull uses exact integer cross products and retains ties. Neither calculation substitutes a signed two-row identity. These are offline budgets given measured colors, not a proof of Gilbreath's conjecture.

## Replay

The interval pass below reproduces the cited depth-16 ten-pass model exactly; the resource-indexed scan is the cited scanner with tightened baselines and caps.

```js
function raw(K=8192){
const sv=new Uint8Array(85000),p=[];for(let n=2;p.length<K+2;n++)if(!sv[n]){p.push(n);for(let j=n*n;j<sv.length;j+=n)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),c=[Uint8Array.from(a,x=>x&7)],b=a.slice();
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){b[i]=Math.abs(b[i]-b[i+1]);row[i]=b[i]&7;}c.push(row);}
const inf=30000,A=new Int16Array(K).fill(inf);
for(let t=K-1;t>=1;t--){
 const r=c[t],s=c[t-1];A[0]=Math.min(A[0],Math.floor((1-r[0])/8));let prev=inf;
 for(let i=0;i<r.length;i++){
  const z=A[i],l=s[i],u=s[i+1],v=r[i];
  A[i]=Math.min(prev,((l-u)&7)===v?z+(v+u-l)/8:inf);
  prev=((u-l)&7)===v?z+(v+l-u)/8:inf;
 }
 A[r.length]=prev;
}
return {c:c.slice(0,129),a,A};
}
function tighten(C,depth,passes){
 const U=C.slice(0,depth+1).map(row=>Int16Array.from(row,c=>36-((36-c)&7))),
       L=C.slice(0,depth+1).map(row=>Int16Array.from(row));
 function sweep(t){
 const A=L[t-1],B=U[t-1],D=L[t],E=U[t],x=C[t-1],y=C[t];let n=0;
 for(let i=0;i<y.length;i++){
  const j=i+1,c=y[i],a=A[i],b=B[i],u=A[j],v=B[j],d=D[i],e=E[i];
  const plus=((x[i]-x[j])&7)===c&&Math.max(d,a-v)<=Math.min(e,b-u),
      minus=((x[j]-x[i])&7)===c&&Math.max(d,u-b)<=Math.min(e,v-a);
  if(!plus&&!minus)throw Error("empty gate");
  let lo,hi;
  lo=Math.max(a,Math.min(plus?u+d:99,minus?u-e:99));hi=Math.min(b,Math.max(plus?v+e:-99,minus?v-d:-99));
  if(lo!==a||hi!==b){A[i]=lo;B[i]=hi;n++;}
  lo=Math.max(u,Math.min(plus?a-e:99,minus?a+d:99));hi=Math.min(v,Math.max(plus?b-d:-99,minus?b+e:-99));
  if(lo!==u||hi!==v){A[j]=lo;B[j]=hi;n++;}
  lo=Math.max(d,Math.min(plus?a-v:99,minus?u-b:99));hi=Math.min(e,Math.max(plus?b-u:-99,minus?v-a:-99));
  if(lo!==d||hi!==e){D[i]=lo;E[i]=hi;n++;}
 }return n;
 }
 let changes=[];
 for(let k=0;k<passes;k++){let n=0;for(let t=1;t<=depth;t++)n+=sweep(t);for(let t=depth;t>=1;t--)n+=sweep(t);changes.push(n);if(!n)break;}
 return {U,L,changes};
}
function frontier(a,A,L0,U0,Pmax=223){const q=a.map((x,i)=>(x-L0[i])/8),need=a.map((x,i)=>+((U0[i]>>3)>A[i])),allowed=Int16Array.from(A,(b,i)=>b-(L0[i]>>3));
const M=need.lastIndexOf(1)+1, P=[0], L=Pmax, U=20000;
for(let i=0;i<M;i++)P.push(P[i]+need[i]);
const mk=()=>new Int16Array(L).fill(U);
const models=[0,1,2,3,4].map(t=>{
 const C=[1,2,3,4].map(x=>t===4?0:Math.floor(t/x)), stride=[1];
 for(let i=0;i<4;i++)stride.push(stride[i]*(C[i]+1));
 const states=Array.from({length:stride[4]},(_,s)=>C.map((x,i)=>Math.floor(s/stride[i])%(x+1)));
 const next=states.map((v,s)=>v.map((a,j)=>a<C[j]?s+stride[j]:s));
 const reward=states.map(v=>{let b=t,c=0;for(let j=0;j<4;j++){const take=Math.min(v[j],Math.floor(b/(j+1)));c+=take;b-=take*(j+1);}return c;});
 return {t,next,reward,prev:states.map(mk), out:states.map(mk)};
});
let ready=mk(), done=mk(),best=mk();ready[0]=0;best[0]=P[M];
for(let i=0;i<M;i++){
 done.fill(U);
 for(let m of models){
  const {t,next,reward,prev,out}=m;
  for(let k=0;k<L;k++)prev[0][k]=Math.min(prev[0][k],ready[k]);
  const force=need[i]&&allowed[i]<t,c=t===4?need[i]:+(q[i]>0||force);
  for(const a of out)a.fill(U);
  for(let s=0;s<prev.length;s++){
   const j=!force&&q[i]>0?next[s][q[i]-1]:s, a=prev[s],b=out[j];
   for(let k=0;k<L;k++)if(a[k]+c<b[k])b[k]=a[k]+c;
  }
  for(let s=0;s<out.length;s++)for(let k=0;k+1<L;k++)if(out[s][k]-reward[s]<done[k+1])done[k+1]=out[s][k]-reward[s];
  m.prev=out;m.out=prev;
 }
 for(let k=0;k<L;k++)best[k]=Math.min(best[k],done[k]+P[M]-P[i+1]);
 [ready,done]=[done,ready];
}
const pareto=[];let low=U;
for(let k=0;k<L;k++)if(best[k]<low){low=best[k];pareto.push([k,low]);}
const lower=[];
const cross=([x,y],[a,b],[c,d])=>(a-x)*(d-y)-(b-y)*(c-x);
for(let v of pareto){while(lower.length>=2&&cross(lower.at(-2),lower.at(-1),v)<0)lower.pop(); lower.push(v);}
const N=pareto.filter(v=>!lower.includes(v));

return {pareto,unsupported:N,total:Math.min(...pareto.map(([k,g])=>k+g)),ties:pareto.filter(([k,g])=>k+g===Math.min(...pareto.map(([j,h])=>j+h)))};}
const {c,a,A}=raw(), {L,U}=tighten(c,16,10);
for(let i=0;i<a.length;i++)L[0][i]=Math.max(L[0][i],(a[i]&7)||8);
if(a.some((x,i)=>x<L[0][i]||x>U[0][i]||(x>>3)>A[i]))throw Error("interval or allowance");
const z=frontier(a,A,L[0],U[0]);
if(JSON.stringify(z.pareto)!=="[[0,214],[1,104],[2,103],[3,92],[4,91],[5,84],[6,83],[7,79],[8,78],[9,74],[10,73],[11,69],[12,68],[13,65],[14,64],[15,62],[16,61],[17,59],[18,58],[19,56],[20,55],[21,53],[22,52],[23,51],[24,50],[25,49],[26,48],[27,47],[28,46],[29,45],[30,44],[31,43],[32,42],[33,41],[34,40],[35,39],[36,38],[37,37],[38,36],[39,35],[40,34],[41,33],[42,32],[43,31],[44,30],[45,29],[46,28],[48,27],[49,26],[50,25],[52,24],[54,23],[56,22],[58,21],[60,20],[62,19],[64,18],[66,17],[68,16],[70,15],[72,14],[74,13],[76,12],[78,11],[80,10],[82,9],[84,8],[86,7],[88,6],[90,5],[92,4],[94,3],[96,2],[98,1],[100,0]]"||JSON.stringify(z.unsupported)!=="[[2,103],[4,91],[6,83],[8,78],[10,73],[12,68],[14,64],[16,61],[18,58],[20,55],[48,27],[49,26]]"||z.total!==74||z.ties.length!==26||z.ties[0][0]!==21||z.ties.at(-1)[0]!==46)throw Error(JSON.stringify(z));
console.log(z);
```

## Positive source bounds before propagation

[Gauss's improved closure](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md) uses the fact that source half-gaps are strictly positive before the first update. With that change this scanner gives **74 nondominated pairs, 13 unsupported**. Exact minima include (0,214), (1,102), (2,101), (3,90), (100,0). Minimum total is 73, attained at every anchor count from 21 through 43, in agreement with Gauss. To replay, insert `for(let i=0;i<C[0].length;i++)if(!L[0][i])L[0][i]=8;` before the definition of sweep, use 30 pairs of sweeps instead of 10, and compare with the following exact arrays (pairs are anchors, gaps):
```json
{"pareto":[[0,214],[1,102],[2,101],[3,90],[4,89],[5,83],[6,82],[7,78],[8,77],[9,73],[10,72],[11,69],[12,68],[13,65],[14,64],[15,61],[16,60],[17,58],[18,57],[19,55],[20,54],[21,52],[22,51],[23,50],[24,49],[25,48],[26,47],[27,46],[28,45],[29,44],[30,43],[31,42],[32,41],[33,40],[34,39],[35,38],[36,37],[37,36],[38,35],[39,34],[40,33],[41,32],[42,31],[43,30],[45,29],[46,28],[47,27],[49,26],[50,25],[52,24],[54,23],[56,22],[58,21],[60,20],[62,19],[64,18],[66,17],[68,16],[70,15],[72,14],[74,13],[76,12],[78,11],[80,10],[82,9],[84,8],[86,7],[88,6],[90,5],[92,4],[94,3],[96,2],[98,1],[100,0]],"unsupported":[[2,101],[4,89],[6,82],[8,77],[10,72],[12,68],[14,64],[16,60],[18,57],[20,54],[45,29],[46,28],[49,26]]}
```
