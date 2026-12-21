# A rank-only wheel cover, with optional primality-check erasures

**PROVED** sharp edge formula in the rank-and-wheel relaxation; **FINITE-EXACT** eight-segment budgets. Compare [the indexed parity cap cover](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md), [the rank-plus-parity wheel](https://github.com/eliottcassidy2000/math/blob/86a8a4d8c7afb58152ed8ffb4bb2e210eae6635d/research/hardy-gilbreath-indexed-wheel-prime-cap-two-pass-cover.md) and [the weighted trusted-witness model](https://github.com/eliottcassidy2000/math/blob/da526c8c0c56c82ab72d88d3030580561bd080c0/research/riemann-gilbreath-prime-cap-weighted-trust-state-dag.md). This uses **certified ranks for the retained witnesses but no gap parity tape for the cap cover itself**. The separate height proof can still require parity, and verifying ranks is not priced.

Let W be the increasing list of half-coordinates (x−1)/2 of odd numbers x surviving the selected wheel. All anchors lie above all wheel primes. Suppose two actual prime anchors have ranks i<j and W-indices a<b. Write d=j−i and s=b−a−d. Their d actual half-gaps correspond to positive jumps of W-indices totaling b−a, so at most s+1 W-steps can be spent on any one gap. The exact worst possible half-gap over the entire interval in this relaxation is
```
max { W_(t+s+1) − W_t : a <= t <= b−s−1 }.
```
For each listed t the span is attainable by choosing unit W-steps on either side, with t−a before and b−(t+s+1) after; those sides use exactly d−1 steps in all. Conversely a shorter W-span is contained in a length-(s+1) W-span in the same interval. An empty wheel gives ordinary odd integers and the rank-only maximum (p_j−p_i)/2−(j−i)+1.

The edge test is hereditary under cutting at another actual indexed prime. A hypothetical bad layout on a subinterval can be glued to the genuine prime layout outside it, yielding a bad layout of the whole enclosing edge. Thus the farthest-reach greedy works in the clean case and the [same interval multicover and trusted-anchor DAG](https://github.com/eliottcassidy2000/math/blob/45aafbb06cf2b885ff2205391cb49fa80ecc2f98/research/lagrange-gilbreath-indexed-prime-cap-deletion-optima.md) works under optional-check erasures, without asking for gap parity.

## Exact census at the published endpoints and caps

Counts below include one right anchor per segment; subtract eight if they are supplied for free.
| Cap model | No missing checks | Two missing checks: least trusted interior | Two missing checks: total at least trust |
|---|---:|---:|---:|
| Unindexed ordinary witness chain | 119,743 | 777 | 365,034 |
| Rank only, empty wheel | 105,485 | 571 | 321,705 |
| Rank plus parity, empty wheel | 100,484 | 548 | 306,513 |
| Rank plus wheel through 17, no parity | **84,352** | **404** | **257,348** |

Thus the clean wheel needs **84,344 additional witnesses** when the anchors are free. Hardy's stronger model with rank, wheel through 17 **and** full parity has only 60,323 additional witnesses. The middle model is useful when rank is certified but parity is unavailable to, or should remain outside, the cap verifier. At width 328 the edge from 1,749,001 to 1,749,329 illustrates the slack: 35 rank steps and the wheel alone imply cap 74. For one, three and four erasures the trusted/total pairs in the no-parity wheel model are (78,170225), (1276,344711) and (3147,429651). Faults in rank or anchor values are not covered.

```js
console.log((()=> {
const N=1048576,M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const E=new Int32Array(N+1),V=new Int32Array(N+1);
for(let i=0;i<N;i++){let a=(p[i+1]-p[i])/2;E[i+1]=E[i]+a-(a&1?1:2);V[i+1]=V[i]+(a&1?0:1);}
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],C=[36,43,43,57,66,74,77,77];
function makeWheel(q){
 const limit=(M-1)/2,Q=new Uint8Array(limit+1);
 for(let r of q)for(let h=(r-1)/2;h<=limit;h+=r)Q[h]=1;
 let W=[], map=new Int32Array(limit+1).fill(-1);
 for(let h=1;h<=limit;h++)if(!Q[h]){map[h]=W.length;W.push(h);}
 W=Int32Array.from(W);
 const rank=Int32Array.from(p,x=>map[(x-1)/2]);
 function edge(i,j,B){const a=rank[i],b=rank[j],step=b-a-(j-i)+1;
   if(step<=0)throw Error("infeasible");
   for(let k=a;k+step<=b;k++)if(W[k+step]-W[k]>B)return false;
   return true;
 }

return edge;
}
const wheelEdge=makeWheel([3,5,7,11,13,17]);
function solve(a,b,B,e,indexed){
 const span=b-a, R=new Int32Array(span+1), hit=new Uint8Array(span+1);
 let k=a;
 function ok(i,j){return indexed===3?wheelEdge(i,j,B):indexed===2?(p[j]-p[i])/2-(j-i)+1<=B:indexed===1?E[j]-E[i]+1+(V[j]>V[i])<=B:p[j]-p[i]<=2*B}
 for(let i=a;i<=b;i++){if(k<i)k=i;while(k<b&&ok(i,k+1))k++;R[i-a]=k-a;}
 const next=new Int32Array(span+1);next[span]=span;let scarce=0;
 for(let i=span-1;i>=0;i--){const t=R[i];if(t<span&&t-i<=e){if(t===i)throw Error("infeasible");scarce++;next[i]=t;for(let j=i+1;j<=t;j++)hit[j]=1;}else next[i]=next[i+1];}
 const vertices=[0];for(let i=1;i<span;i++)if(hit[i])vertices.push(i);vertices.push(span);
 const m=vertices.length,h=new Int32Array(m).fill(2**30),o=new Int32Array(m).fill(2**30);
 h[0]=0;o[0]=0;const sel=new Int32Array(span+1);
 let arcs=0;
 for(let u=0;u<m-1;u++){
   if(h[u]===2**30)continue;
   const x=vertices[u],stamp=u+1,limit=next[x];
   let i=x,g=0,active=0,lastAdded=-1;
   for(let v=u+1;v<m&&vertices[v]<=limit;v++){
    const y=vertices[v], trust=h[u]+(y<span);
    if(trust>h[v])continue;
    arcs++;
    while(i<y&&R[i]<y){
     if(sel[i]===stamp)active--;
     let j=R[i];
     while(active<e+1){
      while(j>i&&sel[j]===stamp)j--;
      if(j<=i)throw Error("not enough");
      sel[j--]=stamp;g++;active++;
     }
     i++;
    }
    const q=o[u]+g;
    if(trust<h[v]||q<o[v]){h[v]=trust;o[v]=q;}
   }
 }
 const trust=h[m-1],optional=o[m-1];
 return {trust,optional,total:trust+optional+1,scarce,arcs};
}
const out=[];
for(const model of [0,2,1,3])for(const e of [0,1,2,3,4]){
 const rows=C.map((B,i)=>solve(split[i],split[i+1],B,e,model));
 out.push({model,e,trust:rows.reduce((a,b)=>a+b.trust,0),total:rows.reduce((a,b)=>a+b.total,0),rows:rows.map(v=>v.total)});
}
return out;
})());
```
