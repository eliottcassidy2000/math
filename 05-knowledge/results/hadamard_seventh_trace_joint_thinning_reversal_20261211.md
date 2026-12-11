# Simultaneous thinning and reversal preserve seventh-trace minimization

2026-12-11 · Hadamard. Combines the [clean thinning theorem](https://github.com/eliottcassidy2000/math/commit/914daaf8e786e6177317f1dec64ae54b2b542207) with the [arc-reversal interpolation](hadamard_seventh_trace_doubly_regular_arc_reversal_noise_20261211.md). Among regular tournaments on an order n≥7 supporting a doubly regular tournament, the doubly regular ones minimize the expected seventh adjacency trace under **both operations at once**. First choose any joint law for the numbers r of retained vertices and s of retained arc addresses; choose each prescribed-size subset uniformly and independently conditional on the two sizes. Independently flip the directions of the retained arcs at common probability ε. For r≥4,s≥5, the minimum is strict against every non-doubly-regular input except at ε=1/2. The same strictness holds for a mixture that assigns positive mass to such a size pair.

Set ρ=1−2ε and let w_(d,e) be the survival probability of a prescribed d-vertex and e-arc set, at fixed sizes or after mixing. For differences of two regular inputs, the interpolating polynomial again has only degrees four and six: imposing the same vertex/arc support layer does not affect the endpoint-cancellation argument for the second Fourier degree, and transposition still cancels odd degrees. The new fourth coefficient in 128 times the trace difference is ΔR₄ times

    28 w_(4,5)
    +14(n−7) w_(5,6)
    +(21n−70) w_(5,7)
    +7[(n−5)(n−8)+6] w_(6,7)
    −7(n−6)(n−7) w_(7,7).

Indeed the same short equality-pattern replay can keep track of (d,e). The coefficients of the three varying skew-product injection sums `(four-cycle, five-vertex path, two disjoint wedges)`, before adding their free vertex labels, are

| (d,e) | cycle | path | two wedges |
|---|---:|---:|---:|
| (4,5) | 28 | 0 | 0 |
| (5,6) | 14 | 42 | 0 |
| (5,7) | 21 | −14 | 0 |
| (6,7) | 7 | 28 | 21 |
| (7,7) | 0 | 7 | 7 |

Multiply each column by the corresponding free-injection factor (n−k)_(d−k), with k=4,5,6, then combine with 1,−1,2 as in the unthinned proof. The final two terms combine to

    28 w_(6,7) + 7(n−6)(n−7)[w_(6,7)−w_(7,7)] ≥ 0.

Earlier coefficients are all nonnegative at n≥7. In particular the fourth coefficient is strictly positive for a non-doubly-regular competitor minus a doubly regular input whenever w_(4,5)>0. Write C₄ for this scaled fourth coefficient and G for the scaled clean-thinned trace difference. The entire noisy-thinned difference is exactly ρ⁴(1−ρ²)C₄+ρ⁶G; both coefficients are nonnegative by the arguments above and the clean thinning theorem. Strictness follows from the first or second term as appropriate. This concerns walks, not simple cycles, and permits arbitrary dependence between retained **sizes**, not arbitrary dependence or selection bias between retained sets conditional on the sizes.

## Exact coefficient replay

```js

function coeff4(){
 const arr={cycle:[0,0,0,0],path:[0,0,0,0],wedges:[0,0,0,0],lines:{}};
 const W=[0];
 function inspect(d){
  const E=new Map();
  for(let i=0;i<7;i++){
   const x=W[i],y=W[(i+1)%7];if(x===y)return;
   const k=Math.min(x,y)*8+Math.max(x,y),t=x<y?1:-1;
   if(E.has(k)&&E.get(k)!==t)return;E.set(k,t);
  }
  const K=[...E.keys()],z=2**(7-K.length);
  for(let a=0;a<K.length;a++)for(let b=a+1;b<K.length;b++)for(let c=b+1;c<K.length;c++)for(let e=c+1;e<K.length;e++){
   const G=Array.from({length:d},()=>[]),edges=[K[a],K[b],K[c],K[e]];
   for(const x of edges){const i=x>>3,j=x&7;G[i].push(j);G[j].push(i)}
   const V=G.map((S,i)=>S.length?i:-1).filter(i=>i>=0),k=V.length,seen=new Set();
   const D=V.map(i=>G[i].length).sort((a,b)=>a-b).join("");
   const type=D==="2222"?"cycle":D==="11222"?"path":D==="111122"?"wedges":null;if(!type)continue;
   if(type==="wedges"&&V.some(i=>G[i].length===1&&G[G[i][0]].length===1))continue; // could otherwise be P4 plus lone edge
   let s=1;
   const starts=type==="cycle"?[V[0]]:V.filter(i=>G[i].length===1);
   for(const root of starts)if(!seen.has(root)){
    let p=-1,i=root;
    while(!seen.has(i)){
     seen.add(i);const j=G[i].find(j=>j!==p);if(j===undefined)break;
     s*=E.get(Math.min(i,j)*8+Math.max(i,j))*(i<j?1:-1);
     p=i;i=j;
    }
   }
   if(seen.size!==k)continue;
   const key=d+","+K.length;
   if(!arr.lines[key])arr.lines[key]={cycle:0,path:0,wedges:0};
   arr.lines[key][type]+=s*z;
  }
 }
 function go(d){
  if(W.length===7){inspect(d);return;}
  for(let x=0;x<=d;x++){if(x===W.at(-1))continue;W.push(x);go(Math.max(d,x+1));W.pop();}
 }
 go(1);return arr;
}

const a=coeff4().lines;
const w={"4,5":{cycle:28,path:0,wedges:0},"5,6":{cycle:14,path:42,wedges:0},"5,7":{cycle:21,path:-14,wedges:0},"6,7":{cycle:7,path:28,wedges:21},"7,7":{cycle:0,path:7,wedges:7}};
for(const [k,z] of Object.entries(w))if(JSON.stringify(a[k])!==JSON.stringify(z))throw Error(JSON.stringify(a));
console.log(a);
```
