# Complete frozen-site fibers, and a one-lie edge check for the 30-cycle

**Finite exact.** Keep all sites and the full distinct prime-length palette, but allow the entire edge set to change. For the [span-683 30-cycle](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md), there are **177** degree-two graphs, of which **62** are single cycles. For [Fermat's span-1103 42-cycle](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md), there are **313,628** degree-two graphs, including **102,479** single cycles. These counts are of physical edge sets, not traversal words or orbits. All wheel conditions stay fixed. This is neither a census over different site sets nor a prime occurrence.

To enumerate, make one variable per eligible shore-to-shore edge. Require one edge per prime label and two per physical site. Whenever a constraint needs zero further edges, reject its remaining undecided edges; if it needs all, take them. Unsatisfied constraints branch disjointly on their exact residual subset, prioritizing the fewest possibilities. Neither propagation nor branching ever uses the eventual connectivity of a graph. Connectivity is checked only at a leaf. Counts at distances ≤6 agree with the [local switch census](https://github.com/eliottcassidy2000/math/blob/f718878c2fb82e57857d0339f2a10e9b02160e56/research/gilbreath-42-guard-six-edge-first-connected-rewire.md). Both counts include the original graph.

## A physical edge-read budget on the 30-cycle

Task: decide whether the unknown single cycle is the original one, not which rival it is. Each fixed question asks whether a particular named edge is present, and no question is repeated. The exact minima are **2** truthful reads, **5** reads to survive one erasure, and **8** reads to survive one incorrect answer. With respectively 1, 2, and 3 hits in every rival's difference support the received data suffice. Necessity follows from ambiguity of erasing all differences, or intersecting the two radius-one Hamming balls at distance at most two.

Here are banks, each pair written (low, high):
    
    truthful: (162,653) (198,641)
    one erasure: (42,551) (132,551) (126,593) (162,653) (198,641)
    one wrong:   (42,551) (42,485) (42,641) (132,551) (162,653)
                 (102,665) (72,575) (198,641)

The replay contains tiny hostile witnesses drawn from the actual connected family, with edge indices in row-major eligible-cell order. For truthful reads the first three supports have empty intersection. At distance two, four reads would need two in each of disjoint A and D. C is disjoint from D, so the two reads in A must lie in A∩C; those miss B, and D can hit B at most once. At distance three, U is disjoint from V∪D, while |V∩D|=1. Therefore at least 3+(3+3−1)=8 distinct reads are forced. This is the [marked observation distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) between identification of one state and reconstruction of the entire carrier.

```js
function run(w,record=false) {
 const n=w.length,L=w.map((x,i)=>Math.abs(x-w[(i+1)%n]));
 const E=[],adj=Array.from({length:2*n},()=>[]),need=new Int8Array(2*n);
 need.fill(2,0,n);need.fill(1,n);
 for(let i=0;i<n;i+=2)for(let j=1;j<n;j+=2){
   const z=L.indexOf(w[j]-w[i]);if(z<0)continue;
   const e=E.length;E.push([i,j,n+z]);for(const c of E[e])adj[c].push(e);
 }
 const old=E.map(([i,j])=>(i+1)%n===j||(j+1)%n===i);
 const av=Int8Array.from(adj,v=>v.length),a=new Int8Array(E.length),stack=[],h={},marks=[];
 let nodes=0,d=0;
 function set(e,s){a[e]=s;stack.push(e);for(const c of E[e]){av[c]--;if(s===1)need[c]--;}if(s===1&&!old[e])d++;}
 function restore(q){while(stack.length>q){const e=stack.pop(),s=a[e];for(const c of E[e]){av[c]++;if(s===1)need[c]++;}if(s===1&&!old[e])d--;a[e]=0;}}
 function go(){
  nodes++;const q=stack.length;let change=true;
  while(change){
   change=false;
   for(let c=0;c<2*n;c++){
    if(need[c]<0||av[c]<need[c]){restore(q);return;}
    if(av[c]&&(need[c]===0||av[c]===need[c])){
     const s=need[c]===0?-1:1;
     for(const e of adj[c])if(!a[e])set(e,s);
     change=true;
    }
   }
  }
  let cBest=-1,v=Infinity;
  for(let c=0;c<2*n;c++)if(need[c]){
   const m=av[c],u=need[c]===1?m:m*(m-1)/2;if(u<v){v=u;cBest=c;}
  }
  if(cBest<0){
   const M=Array.from({length:n},()=>[]);
   for(let e=0;e<E.length;e++)if(a[e]===1){const [i,j]=E[e];M[i].push(j);M[j].push(i);}
   const Q=[0],seen=new Set(Q);for(let u=0;u<Q.length;u++)for(const j of M[Q[u]])if(!seen.has(j)){seen.add(j);Q.push(j);}
   h[d]??=[0,0];h[d][+(Q.length===n)]++;
   if(record&&d&&Q.length===n)marks.push(E.flatMap((_,e)=>old[e]!==(a[e]===1)?[e]:[]));
   restore(q);return;
  }
  const list=adj[cBest].filter(e=>!a[e]),s=stack.length,k=need[cBest];
  function test(e,f){for(const g of list)set(g,(g===e||g===f)?1:-1);go();restore(s);}
  if(k===1)for(const e of list)test(e,-1);
  else for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++)test(list[i],list[j]);
  restore(q);
 }
 go();return {E,h,nodes,marks};
}
const R=[0,683,42,551,132,485,126,593,162,653,252,635,78,467,6,623,102,665,12,671,72,575,96,545,198,641,48,617,30,677];
const F=[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091];
const a=run(R,true), b=run(F);
const sums=x=>Object.values(x.h).reduce(([u,v],[p,q])=>[u+p,v+q],[0,0]);
if(String(sums(a))!=="115,62"||String(sums(b))!=="211149,102479"||b.nodes!==1785837)throw Error("census");
const banks=[[[162,653],[198,641]],[[42,551],[132,551],[126,593],[162,653],[198,641]],[[42,551],[42,485],[42,641],[132,551],[162,653],[102,665],[72,575],[198,641]]];
banks.forEach((B,i)=>{
 const q=B.map(([u,v])=>a.E.findIndex(([j,k])=>R[j]===u&&R[k]===v));
 if(q.some(e=>e<0)||a.marks.some(A=>q.filter(e=>A.includes(e)).length<i+1))throw Error("bank");
});
const A=[13,18,31,35,39,41,43,48,52,54,57,60,61,62,70,72,80,81,90,91,92,93,97,100];
const B=[13,19,73,74,85,86,88,93], T=[8,12,23,25,31,34,42,46,59,61,70,71,72,73,77,80,88,92];
const C=[23,25,31,33,42,46,59,61,70,73,77,80],D=[8,9,14,20,82,85];
const V=[7,12,13,19,68,72,75,79,85,86,98,99],U=C;
const I=(X,Y)=>X.filter(z=>Y.includes(z));
if([A,B,T,C,D,V].some(s=>!a.marks.some(t=>String(s)===String(t))))throw Error("hostile support");
if(I(I(A,B),T).length||I(A,D).length||I(C,D).length||I(I(A,C),B).length||I(D,B).length!==1)throw Error("small banks");
if(I(U,V).length||I(U,D).length||I(V,D).length!==1)throw Error("one-lie lower bound");
```
